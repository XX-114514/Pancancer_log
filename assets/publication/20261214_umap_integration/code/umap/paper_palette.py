"""PanCancer paper colour system (v1, 2026-12-13).

One source of truth for every figure. Design rules:
  * Each lineage owns one hue family; its subtypes are shades within that
    family, so the 8-parent view and the 44-identity view read as one system.
  * Biologically adjacent lineages sit on adjacent hues
    (B → Plasma: blue → indigo; CD4 → CD8 → NK: green → teal → plum;
    Myeloid: amber; Endothelial: crimson; Stromal: earth/olive).
  * Malignant cells use a warm neutral so the TME stays legible on the atlas;
    unannotated cells are a light cool grey drawn underneath.
  * Cancer types use a separate organ-grouped palette (one hue per organ
    system), never reused for cell identities in the same panel.
"""

# ---- Neutrals / typography -------------------------------------------------
INK = '#1E2933'        # titles, labels
MUTED = '#66737E'      # axis arrows, secondary text
RULE = '#C9D1D7'       # thin rules, leader lines
BACKDROP = '#E3E7EA'   # unannotated cells drawn underneath
PANEL_BG = '#FFFFFF'
FONT = ['Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans']

# ---- Lineage (parent) colours: mid-tone of each family --------------------
PARENT = {
    'B':           ('B cells',      '#3F6FB0'),
    'Plasma':      ('Plasma cells', '#6B5BB0'),
    'CD4T':        ('CD4 T',        '#4F9A52'),
    'CD8T':        ('CD8 T',        '#1E8A83'),
    'ILC':         ('NK / ILC',     '#B0518C'),
    'Myeloid':     ('Myeloid',      '#E0892E'),
    'Endothelial': ('Endothelial',  '#C83A47'),
    'Stromal':     ('Stromal',      '#9A7149'),
}

# ---- Atlas overview (integration_v2: tme_v1 compartment + malignant) ------
ATLAS = {
    'Malignant':                ('Malignant',                 '#D3B794'),
    'T_NK':                     ('T / NK',                    '#2E8F6E'),
    'B_plasma':                 ('B / Plasma',                '#4F63B0'),
    'myeloid':                  ('Myeloid',                   '#E0892E'),
    'endothelial':              ('Endothelial',               '#C83A47'),
    'stromal':                  ('Stromal',                   '#9A7149'),
    'epithelial_nonmalignant':  ('Epithelial (non-malignant)', '#E3B5C6'),
    'melanocytic_nonmalignant': ('Melanocytic (non-malignant)', '#3D3B55'),
    'unresolved':               ('Unresolved',                '#B9C2C9'),
}

# ---- 44 fine identities (R4 node names), grouped by parent ----------------
IDENTITY = {
    # Order = frozen preprint numbering (R4_preprint_20261120_v1 atlas npz `nodes`; label i+1).
    # B — blue
    'B_GC_RGS13':           ('GC B',               '#17386E'),
    'B_atypical_ZEB2':      ('Atypical B',         '#2F5C9E'),
    'B_mem_GPR183':         ('Memory B',           '#5F8FD0'),
    'B_naive_FCER2':        ('Naive B',            '#A7C4EA'),
    # Plasma — indigo / violet
    'Plasma_IgA_IGHA1':     ('IgA plasma',         '#4B3D96'),
    'Plasma_IgD_IGHD':      ('IgD plasma',         '#CFC8EE'),
    'Plasma_IgG_IGHG1':     ('IgG plasma',         '#7A6BC4'),
    'Plasma_IgM_IGHM':      ('IgM plasma',         '#A89DDB'),
    # CD4 T — green
    'CD4T_Tfh-like_CXCL13': ('CD4 Tfh-like',       '#4E9A45'),
    'CD4T_Tm_IL7R':         ('CD4 Tm',             '#7DBF68'),
    'CD4T_Treg_FOXP3':      ('Treg',               '#2D6E2F'),
    'CD4T_naive_CCR7':      ('CD4 naive',          '#B9DCA3'),
    'CD4T_prolif_MKI67':    ('CD4 proliferating',  '#A3A83A'),
    # CD8 T — teal
    'CD8T_Tem_GZMK':        ('CD8 Tem',            '#53B5A8'),
    'CD8T_Temra_GZMH':      ('CD8 Temra',          '#22897F'),
    'CD8T_Tex_LAG3':        ('CD8 Tex',            '#0E5653'),
    'CD8T_naive_CCR7':      ('CD8 naive',          '#A6DCD3'),
    'CD8T_prolif_MKI67':    ('CD8 proliferating',  '#5FA3C4'),
    # NK / ILC — plum / magenta
    'ILC_NK-CD56bright_XCL1': ('NK CD56bright',    '#E39BC8'),
    'ILC_NK-CD56dim_FCGR3A':  ('NK CD56dim',       '#A3407F'),
    # Myeloid — amber → gold → rust
    'Mye_Mac_FOLR2':        ('Mac FOLR2',          '#E58A2B'),
    'Mye_Mac_LGMN':         ('Mac LGMN',           '#B85B1A'),
    'Mye_Mac_MARCO':        ('Mac MARCO',          '#F2A65A'),
    'Mye_Mast_TPSAB1':      ('Mast',               '#8E3B1E'),
    'Mye_Mono_VCAN':        ('Monocyte',           '#F6C36B'),
    'Mye_Neutrophil_G0S2':  ('Neutrophil',         '#E8D25A'),
    'Mye_cDC1_CLEC9A':      ('cDC1',               '#8A5A12'),
    'Mye_cDC2_CD1C':        ('cDC2',               '#C99A2E'),
    'Mye_mregDC_LAMP3':     ('mregDC',             '#D9733F'),
    'Mye_pDC_LILRA4':       ('pDC',                '#F3DEA6'),
    # Endothelial — crimson / rose
    'Endo_arterial_GJA5':   ('Arterial EC',        '#7D1A2B'),
    'Endo_capillary_CA4':   ('Capillary EC',       '#D2505C'),
    'Endo_capven_COL15A1':  ('Cap-venous EC',      '#E8878B'),
    'Endo_lymphatic_CCL21': ('Lymphatic EC',       '#B5677F'),
    'Endo_tip_ESM1':        ('Tip EC',             '#F2B7B0'),
    'Endo_venous_ACKR1':    ('Venous EC',          '#AE2E3E'),
    # Stromal — earth / sand / olive
    'Str_CAF-inflam_CXCL8':        ('iCAF',         '#A6784D'),
    'Str_CAF-matrix_COL11A1':      ('matCAF',       '#6E4A2B'),
    'Str_Fib-subepithelial_PDGFRA':('Subepithelial Fib', '#C9A57E'),
    'Str_Fib_APOD':                ('Fib APOD',     '#E1CBAA'),
    'Str_Fib_CCL19':               ('Fib CCL19',    '#8F8A55'),
    'Str_Fib_PI16':                ('Fib PI16',     '#BDB77E'),
    'Str_Pericyte_RGS5':           ('Pericyte',     '#6A6B3A'),
    'Str_SMC_MYH11':               ('SMC',          '#4B4F2C'),
}


# ---- Cancer types: one hue per organ system --------------------------------
CANCER_GROUPS = [
    ('Brain',              '#6C5BA6', ['Diffuse glioma']),
    ('Head & neck',        '#3E7CB1', ['Head and neck squamous cell carcinoma', 'Nasopharyngeal carcinoma']),
    ('Lung & pleura',      '#4FA3C7', ['NSCLC', 'Mesothelioma']),
    ('Breast',             '#D96B9A', ['Breast cancer']),
    ('Hepatobiliary',      '#8C6A2F', ['Hepatocellular carcinoma', 'Intrahepatic cholangiocarcinoma']),
    ('Upper GI',           '#E0892E', ['Gastric cancer', 'Esophageal cancer']),
    ('Pancreas',           '#E8B83A', ['Pancreatic ductal adenocarcinoma', 'Pancreatic neuroendocrine tumor']),
    ('Colorectal',         '#C0503A', ['Colorectal cancer']),
    ('Kidney',             '#3C8F5A', ['Renal cell carcinoma', 'Renal medullary carcinoma']),
    ('Bladder & prostate', '#7FB069', ['Bladder cancer', 'Prostate cancer']),
    ('Gynaecologic',       '#B0518C', ['Ovarian cancer', 'Cervical cancer', 'Endometrial cancer']),
    ('Skin & eye',         '#5A4636', ['Cutaneous melanoma', 'Acral melanoma', 'Basal cell carcinoma', 'Uveal melanoma']),
    ('Thyroid',            '#2A9D8F', ['Papillary thyroid carcinoma']),
    ('Mesenchymal',        '#8A8F98', ['Osteosarcoma', 'Soft tissue sarcoma']),
    ('Lymphoma',           '#2F3E66', ['Diffuse large B-cell lymphoma']),
]

# ---- Continuous scales -------------------------------------------------------
EXPRESSION = ['#EEF1F4', '#CFE0EC', '#8FB5D6', '#4E7FB8', '#2B4C8F', '#1B2A5C']  # feature plots
DENSITY = ['#F4F1EA', '#E9D3A8', '#E0A35C', '#C8612E', '#8E2A2A']                # density / scores
DIVERGING = ['#2B5C8A', '#7FA6C9', '#F5F5F3', '#E19A83', '#B03A2E']             # z-scores, logFC

# ---- Cellular modules (CoVarNet K15) ---------------------------------------
MODULES = ['#3F6FB0', '#E0892E', '#1E8A83', '#C83A47', '#6B5BB0', '#9A7149', '#B0518C',
           '#4F9A52', '#5FA3C4', '#D2A62B', '#7D1A2B', '#8F8A55', '#E39BC8', '#2F3E66', '#A6784D']

# ---- Clinical / binary --------------------------------------------------------
BINARY = {'yes': '#1E2933', 'no': '#D5DBE0'}
RESPONSE = {'Responder': '#2E8F6E', 'Non-responder': '#C83A47', 'NA': '#B9C2C9'}
TREATMENT = {'Treatment-naive': '#9DB4C8', 'Treated': '#2B4C8F'}


def _shade(hex_color, t):
    """Mix toward white (t>0) or black (t<0)."""
    h = hex_color.lstrip('#')
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    if t >= 0:
        r, g, b = (round(c + (255 - c) * t) for c in (r, g, b))
    else:
        r, g, b = (round(c * (1 + t)) for c in (r, g, b))
    return f'#{r:02X}{g:02X}{b:02X}'


def cancer_colors():
    """Cancer → colour, shading members within each organ hue."""
    out = {}
    for _, base, members in CANCER_GROUPS:
        n = len(members)
        steps = [0.0] if n == 1 else [(-0.30 + 0.75 * k / (n - 1)) for k in range(n)]
        for m, t in zip(members, steps):
            out[m] = _shade(base, t)
    return out


def identity_parent(node):
    for prefix, parent in [('B_', 'B'), ('Plasma_', 'Plasma'), ('CD4T_', 'CD4T'), ('CD8T_', 'CD8T'),
                           ('ILC_', 'ILC'), ('Mye_', 'Myeloid'), ('Endo_', 'Endothelial'), ('Str_', 'Stromal')]:
        if node.startswith(prefix):
            return parent
    raise KeyError(node)
