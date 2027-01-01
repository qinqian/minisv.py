"""Read HP and PS as a single, unambiguous BAM observation."""


def phase_pair(read):
    if not (read.has_tag("HP") and read.has_tag("PS")):
        return None
    tags = [(k, v) for k, v in read.get_tags() if k in ("HP", "PS")]
    if len(tags) != 2:
        return None
    pair = dict(tags)
    hp, ps = pair["HP"], pair["PS"]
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
