"""The four pseudopotential-localisation schemes compared in the paper -> QMCPACK input switches.

QMCPACK manual (Hamiltonian chapter): the `DLA` attribute of <pairpot type="pseudo"> selects the
determinant localisation approximation; (Methods chapter): `nonlocalmoves` = no | v0 | v1 | v3 selects
the T-move variant ("no" = locality approximation).  Hence:

    scheme | DLA | nonlocalmoves
    -------+-----+---------------
    LA     | no  | no
    TM     | no  | v0 / v1 / v3
    DLA    | yes | no
    DTM    | yes | v0 / v1 / v3
"""

SCHEME_DESCRIPTION = {
    "LA": "locality approximation",
    "TM": "T-move",
    "DLA": "determinant locality approximation",
    "DTM": "determinant T-move",
}


def scheme_settings(name, tmove_variant="v1"):
    """Return {'dla': 'yes'|'no', 'tmove': 'no'|'v0'|'v1'|'v3'} for a scheme name."""
    if tmove_variant not in ("v0", "v1", "v3"):
        raise ValueError("tmove_variant must be v0, v1 or v3, got %r" % tmove_variant)
    table = {
        "LA": {"dla": "no", "tmove": "no"},
        "TM": {"dla": "no", "tmove": tmove_variant},
        "DLA": {"dla": "yes", "tmove": "no"},
        "DTM": {"dla": "yes", "tmove": tmove_variant},
    }
    if name not in table:
        raise ValueError("unknown scheme %r (choose from %s)" % (name, ", ".join(table)))
    return table[name]
