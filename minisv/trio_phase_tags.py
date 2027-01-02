"""Read HP and PS as a single, unambiguous BAM observation."""


def phase_pair(read):
    if not (read.has_tag("HP") and read.has_tag("PS")):
        return None
    if sum(k in ("HP", "PS") for k, _ in read.get_tags()) != 2:
        return None
    # pysam 0.22.1 can decode unsigned BAM integers as signed in get_tags().
    hp = read.get_tag("HP")
    ps = read.get_tag("PS")
    if (
        not isinstance(hp, int)
        or isinstance(hp, bool)
        or hp not in (1, 2)
        or not isinstance(ps, int)
        or isinstance(ps, bool)
        or ps < 0
    ):
        return None
    return hp, ps
