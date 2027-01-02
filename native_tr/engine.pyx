# distutils: language=c++
# cython: language_level=3
from libcpp.string cimport string
from libcpp.vector cimport vector


cdef extern from "backend.hpp":
    string consensus52(const vector[string]& reads) except +

def poa(sequences, *, algorithm, genmsa):
    """Only the global, consensus-only signature used by V4.1 is supported."""
    if type(algorithm) is not int or algorithm != 1 or genmsa is not False:
        raise ValueError("Only algorithm=1, genmsa=False is supported")
    if not isinstance(sequences, (list, tuple)) or not 1 <= len(sequences) <= 16:
        raise ValueError("Expected a panel of 1 to 16 DNA strings")
    cdef vector[string] reads
    cdef string result
    for seq in sequences:
        if not isinstance(seq, str) or not 1 <= len(seq) <= 4096:
            raise ValueError("Expected a nonempty DNA string of at most 4096 bases")
        reads.push_back(seq.encode('ascii'))
    result = consensus52(reads)
    return result.decode('ascii'), []
