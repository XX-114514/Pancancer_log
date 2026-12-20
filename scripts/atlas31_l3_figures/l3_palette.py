"""L3 colour system: the project's paper palette extended to the ten L3 sub-lineages.

House rule kept unchanged (paper_palette.py): each lineage owns one hue family and its subtypes are shades within
that family, so the sub-lineage view and the label view read as one system. The ten L3 groups map onto the eight
paper families; the three myeloid groups are given separated steps of the amber family so DC, granulocyte and
mono/macrophage stay distinguishable from one another.

Labels marked for review by ADR-0008 (doublet_like, unresolved, singlesource) are drawn in the house neutral
instead of a family shade, so a reader never mistakes one for a named subtype.
"""
import paper_palette as P

INK, MUTED, RULE, BACKDROP, FONT = P.INK, P.MUTED, P.RULE, P.BACKDROP, P.FONT
FLAG = '#AEB7BE'          # labels ADR-0008 marks for review
_shade = P._shade

# group -> (display name, hue). Amber family is split three ways for the myeloid groups.
GROUP = {
    'CD4T':     ('CD4$^+$ T',                    P.PARENT['CD4T'][1]),
    'CD8T':     ('CD8$^+$ T',                    P.PARENT['CD8T'][1]),
    'NKILC':    ('NK / ILC / unconv. T',         P.PARENT['ILC'][1]),
    'MonoMac':  ('Monocyte / macrophage',        P.PARENT['Myeloid'][1]),
    'DC':       ('Dendritic cell',               _shade(P.PARENT['Myeloid'][1], -0.42)),
    'Gran':     ('Granulocyte / mast',           _shade(P.PARENT['Myeloid'][1], 0.38)),
    'B':        ('B cell',                       P.PARENT['B'][1]),
    'Plasma':   ('Plasma cell',                  P.PARENT['Plasma'][1]),
    'FibMural': ('Fibroblast / mural',           P.PARENT['Stromal'][1]),
    'EC':       ('Endothelial cell',             P.PARENT['Endothelial'][1]),
}
ORDER = ['CD4T', 'CD8T', 'NKILC', 'MonoMac', 'DC', 'Gran', 'B', 'Plasma', 'FibMural', 'EC']


# Within one sub-lineage panel the lineage identity is carried by the panel itself, so the labels need hues that
# are told apart, not shades of one hue: a 20-label monochrome ramp cannot be read off a UMAP or a stacked bar.
# This is the convention of the pan-cancer atlases the L3 layer follows (Zheng 2021, Chu 2023, Cheng 2021).
# The hues are the paper palette's own eight family bases, taken at three lightness steps and ordered so that
# consecutive labels never come from the same family; the family system still governs the sub-lineage view.
_FAMILY_CYCLE = [P.PARENT[k][1] for k in ('CD8T', 'Endothelial', 'Myeloid', 'B', 'Stromal', 'ILC', 'CD4T', 'Plasma')]
WITHIN = [_shade(h, t) for t in (-0.30, 0.00, 0.34) for h in _FAMILY_CYCLE]


def label_colors(group, names, flagged):
    """Distinct hues for the named labels of one sub-lineage; labels ADR-0008 marks for review take the neutral.

    `names` must already be in display order (largest first), so the biggest subtypes get the first, most
    separated hues and any colour reuse falls on the smallest ones.
    """
    named = [n for n in names if not flagged.get(n)]
    out = {n: WITHIN[i % len(WITHIN)] for i, n in enumerate(named)}
    for n in names:
        out.setdefault(n, FLAG)
    return out


def text_color(hex_color):
    """A darker version of a mark's colour, for the label that names it (house convention)."""
    return _shade(hex_color, -0.45)
