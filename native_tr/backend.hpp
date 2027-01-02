#pragma once
#include <stdexcept>
#include <string>
#include <vector>
#include "minipoa.h"

// V5.2-A calls this once per frozen consensus panel, never per trio.
inline std::string consensus52(const std::vector<std::string>& reads) {
    // Bound both dimensions before narrowing lengths and indices for minipoa.
    if (reads.empty() || reads.size() > 16)
        throw std::invalid_argument("expected 1 to 16 sequences");
    para_t p{};
    p.thread = 1;
    p.match = 5;
    p.mismatch = -4;
    // minipoa uses open + k*extend. Match SPOA's first gap (-8 then -6).
    // minipoa 1.4.3 does not implement a second affine branch.
    p.gap_open1 = -2;
    p.gap_ext1 = -6;
    p.b=100; p.f=40; p.k=19; p.mm_w=10; p.bw=1000; p.poa_w=20000;
    p.result=0; p.enable_seeding=false; p.progressive_poa=false; p.ab_band=false;
    initPara(&p);
    std::vector<seq_t> seqs(reads.size());
    for (size_t i=0;i<reads.size();++i) {
        auto const& s=reads[i];
        if (s.empty() || s.size()>4096 || s.find_first_not_of("ACGTN")!=std::string::npos)
            throw std::invalid_argument("unsupported DNA panel member");
        seqs[i].seq=s;
        seqs[i].name=std::to_string(i);
    }
    graph dag;
    dag.init(&p);
    minimizer_t mm(&p,seqs);
    aligned_buff_t scratch;
    for(size_t i=0;i<seqs.size();++i) {
        if (mm.ord.at(i)!=int(i)) throw std::logic_error("input order changed");
        auto const& s=seqs[i].seq;
        auto trace=alignment(&p,&dag,&mm,int(i),s.c_str(),int(s.size()),&scratch);
        dag.add_path(&p,int(i),trace,nullptr,1);
        dag.topsort(&p,i+1==seqs.size());
    }
    dag.build_consensus();
    if (dag.cons.empty()) throw std::runtime_error("missing consensus");
    return dag.cons;
}
