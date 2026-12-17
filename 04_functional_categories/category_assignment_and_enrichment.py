#!/usr/bin/env python3
"""
category_assignment_and_enrichment.py

Functional category assignment and category enrichment for the Biomphalaria sudanica
transcriptome: produces the Category columns of Supplementary Table S1 and the gene
assignments and enrichment of Supplementary Table S4.

Inputs
  --s1       Supplementary Table S1 workbook. Sheet All_genes lists every gene tested for
             differential expression and must carry geneID, Gene_Name, PANTHER_family,
             InterPro_Accession_description and, for each contrast in CONTRASTS, the
             <contrast>_edgeR and <contrast>_DESeq2 call columns (Up / Down / Not_Sig).
  --curated  Curated_category_assignments.csv (geneID, Category, Reason): genes whose category was
             fixed by curation of gene families in this study (IAP family, caspases and other
             cell-death regulators, Toll/NF-kB pathway members, thioester-containing proteins,
             biomphalysins and glabralysins, C-type lectins, chitinases, MIF, RIG-like
             receptors and a few individually assigned genes). Applied before the keyword rules.
  --out      Output directory (created if absent).

Method
  1. Scope: every tested gene (every row of sheet All_genes).
  2. Curated assignments are applied first.
  3. Every other gene is compared with the keyword rules in RULES, in order; the first rule
     that matches assigns the category. Keywords are matched as whole words (case-insensitive,
     bounded by non-alphanumeric characters) in the fields named by the rule's scope: the gene
     name (N), the PANTHER family name (P) and/or the InterPro domain descriptions (I).
     Category_evidence is "name-level" when the keyword is found in the gene name or the PANTHER
     family name and "domain-only" when it is found in an InterPro description or in a gene
     name that only names a domain.
  4. Genes matching no rule are "Unclassified / no diagnostic evidence".
  5. Enrichment: a consensus differentially expressed gene (DEG) of a contrast is a gene called
     Up or Down by both edgeR and DESeq2 in the same direction. For each of the seven
     exposure-versus-control contrasts and each direction, each category is tested for over- or
     under-representation among the consensus DEGs of that list relative to all tested genes
     (two-sided Fisher's exact test on the 2x2 table list/not-list x category/not-category).
     Benjamini-Hochberg correction is applied across all category tests (19 categories x 14
     lists). Unclassified genes are counted in the lists and in the reference set but are not
     tested.

Outputs (written to --out)
  Category_assignments.csv  geneID, Gene_Name, Category, Category_evidence, Category_reason
  Category_enrichment.csv   contrast, dir, n, cat, k, pct, bg, OR, p, q
  Category_rules.csv        priority, category, scope, keywords

Requirements: Python 3.9+, pandas, numpy, scipy, statsmodels, openpyxl.

Usage
  python3 category_assignment_and_enrichment.py \
      --s1 Table_S1.xlsx --curated Curated_category_assignments.csv --out out/
"""
import argparse, re, sys
import pandas as pd, numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

CONTRASTS = ['K_8h', 'N_8h', 'K_24h', 'N_24h', 'Kres_72h', 'Kinf_72h', 'N_72h']
UNCLASSIFIED = 'Unclassified / no diagnostic evidence'

# (category, scope, keywords) in priority order. Scope: N = gene name, P = PANTHER family,
# I = InterPro descriptions.
RULES = [
 ('Apoptosis & cell-death regulation', 'NIP',
  ['bir repeat', 'baculoviral iap repeat', 'inhibitor of apoptosis', 'caspase', 'peptidase c14', 'bcl-2', 'bcl2', 'bh3',
   'apoptosis regulator', 'apoptotic protease-activating factor', 'apaf', 'death domain', 'death effector domain',
   'caspase recruitment domain', 'card domain', 'apoptosis-inducing factor', 'endonuclease g', 'fas-associated', 'fadd',
   'tradd', 'cradd', 'diablo', 'smac', 'htra2', 'programmed cell death']),
 ('Transposable element / retroelement proteins', 'NI',
  ['reverse transcriptase', 'rna-directed dna polymerase', 'retrotransposon', 'transposon', 'transposase',
   'transposable element', 'integrase, catalytic core', 'integrase zinc-binding', 'integrase core',
   'ribonuclease h domain', 'rnase h domain', 'piggybac', 'mariner', 'harbinger', 'helitron', 'ty3/gypsy', 'gypsy',
   'copia', 'bel/pao', 'jockey', 'line-1', 'orf2', 'tigger', 'zinc knuckle', 'cchc-type']),
 ('Pathogen defense', 'N',
  ['c-type lectin', 'c-type lectin-like', 'galectin', 'h-type lectin', 'fucolectin', 'tachylectin', 'techylectin',
   'ficolin', 'intelectin', 'mannose receptor', 'mannose-binding protein', 'mannose-binding lectin', 'collectin',
   'cd209', 'perlucin', 'nattectin', 'ladderlectin', 'snaclec', 'lectin bra', 'hepatic lectin',
   'asialoglycoprotein receptor', 'surfactant-associated protein', 'c-type lectin domain family', 'lectin-like',
   r'lectin\d', 'apextrin', 'dermatopontin', 'hemocytin', 'granulin', 'conserved regulator of innate immunity',
   'fibrinogen', 'c1q domain', 'complement c1q', 'complement c3', 'complement c4', 'complement c5', 'cd109', 'alpha-2-macroglobulin']),
 ('Pathogen defense', 'NP',
  ['beta-1,3-glucan-binding', 'gram-negative bacteria-binding', 'peptidoglycan', 'pgrp', 'lysm', 'lysozyme',
   'fibrinogen-related', 'frep', 'crep', 'thioester-containing', 'macpf', 'perforin', 'aerolysin', 'biomphalysin', 'bpi',
   'lipopolysaccharide-binding', 'saposin', 'achacin', 'aplysianin', 'macin', 'defensin', 'crustin', 'toll-like receptor',
   'tir domain', 'toll/interleukin-1', 'interleukin-1 receptor', 'myd88', 'irak', 'interleukin-1 receptor-associated',
   'tnf receptor-associated factor', r'traf\d', 'nf-kappa-b', 'kappa-b', 'c-rel', 'rel homology', 'i-kappa-b', 'ikk',
   'nemo', 'tak1', 'tab[123]', 'ecsit', 'tollip', 'toll-interacting', 'pellino',
   'tumor necrosis factor alpha-induced protein 3', 'dscam', 'scavenger receptor cysteine-rich', 'srcr', 'dmbt1', 'rig-i',
   'dicer', 'argonaute', 'stimulator of interferon', 'hemagglutinin/amebocyte', 'prophenoloxidase', 'phenoloxidase',
   'tyrosinase', 'hemocyanin', 'dual oxidase', 'duox', 'nitric oxide synthase', 'nadph oxidase']),
 ('Protease inhibitors', 'NP',
  ['serpin', 'serine protease inhibitor', 'serine proteinase inhibitor', 'kunitz', 'kazal', 'antistasin', 'cystatin',
   'tissue inhibitor of metalloproteinase', 'timp', 'alpha-1-antitrypsin', 'ovomucoid', 'protease inhibitor',
   'proteinase inhibitor', 'thyropin', 'pacifastin', 'leukocyte elastase inhibitor', 'whey acidic protein']),
 ('Proteolytic enzymes', 'NP',
  ['peptidase', 'protease', 'proteinase', 'cathepsin', 'metalloprotease', 'metalloproteinase', 'astacin', 'adamts',
   r'adam\d+', 'disintegrin and metalloproteinase', 'carboxypeptidase', 'aminopeptidase', 'dipeptidyl peptidase',
   'dipeptidase', 'trypsin', 'chymotrypsin', 'elastase', 'legumain', 'calpain', 'signal peptidase', 'rhomboid',
   'presenilin', 'furin', 'kallikrein', 'plasminogen', 'thrombin', 'neprilysin', 'endothelin-converting', 'meprin',
   'tolloid', 'kyphoscoliosis']),
 ('Molecular chaperones & protein folding', 'NP',   # folding enzymes, before the metabolic 'isomerase' rule
  ['protein disulfide-isomerase', 'peptidyl-prolyl', 'cyclophilin', 'fk506-binding', 'fkbp', 'calreticulin', 'calnexin',
   'heat shock', r'hsp\d+', 'dnaj', 't-complex', 'prefoldin', 'chaperon']),
 ('Core metabolic enzymes (carbohydrate/lipid/amino-acid/energy)', 'NP',   # respiratory chain, before the redox rule
  ['cytochrome c oxidase', 'nadh dehydrogenase', 'ubiquinol', 'atp synthase', 'succinate dehydrogenase',
   'cytochrome b-c1', 'cytochrome c1', 'electron transfer flavoprotein', 'nadh-ubiquinone', 'ubiquinone oxidoreductase']),
 ('Redox, detoxification & xenobiotic-metabolism enzymes', 'NP',
  ['cytochrome p450', 'glutathione s-transferase', 'glutathione peroxidase', 'peroxidase', 'peroxiredoxin', 'thioredoxin',
   'glutaredoxin', 'superoxide dismutase', 'catalase', 'monooxygenase', 'flavin-containing monooxygenase',
   'aldo-keto reductase', 'aldehyde dehydrogenase', 'alcohol dehydrogenase', 'sulfotransferase',
   'udp-glucuronosyltransferase', 'glucuronosyltransferase', 'carboxylesterase', 'cholinesterase', 'acetylcholinesterase',
   'epoxide hydrolase', r'nad\(p\)h dehydrogenase', 'quinone oxidoreductase', 'metallothionein', 'ferritin',
   'multicopper oxidase', 'laccase', 'hephaestin', 'ceruloplasmin', 'cupredoxin', 'amine oxidase', 'xanthine',
   'heme oxygenase', 'biliverdin', 'glutathione synthetase', 'gamma-glutamyl', 'sulfhydryl oxidase',
   'oxidation resistance', 'selenoprotein', 'methionine sulfoxide reductase',
   'reductase', 'oxidoreductase', 'oxidase', 'dioxygenase', 'hydroxylase', 'dehydrogenase/reductase',
   'short-chain dehydrogenase', 'glutathione hydrolase', 'glutathione']),
 ('Core metabolic enzymes (carbohydrate/lipid/amino-acid/energy)', 'NP',
  ['glycosyltransferase', 'galactosyltransferase', 'fucosyltransferase', 'sialyltransferase',
   'acetylglucosaminyltransferase', 'acetylgalactosaminyltransferase', 'mannosyltransferase', 'glucosyltransferase',
   'xylosyltransferase', 'glycoside hydrolase', 'glycosyl hydrolase', 'glycosidase', 'endoglucanase', 'cellulase',
   'amylase', 'chitinase', 'chitin synthase', 'chitin deacetylase', 'glucosidase', 'galactosidase', 'hexosaminidase',
   'mannosidase', 'fucosidase', 'glucuronidase', 'heparanase', 'hyaluronidase', 'lactase', 'sulfatase', 'lipase',
   'phospholipase a', 'acyltransferase', 'acyl-coa', 'fatty acid', 'elongation of very long chain', 'desaturase',
   'atp synthase', 'fatty acid synthase', 'glutamine synthetase', 's-adenosylmethionine synthase', 'ceramide', 'sphingo',
   'carboxylase', 'decarboxylase', 'transaminase', 'aminotransferase', 'dehydrogenase', 'aldolase', 'enolase',
   'transketolase', 'cytochrome c oxidase', 'nadh dehydrogenase', 'ubiquinol', 'carbamoyl', 'arginase', 'ornithine',
   'urease', 'phosphoenolpyruvate', 'pyruvate', 'citrate', 'isocitrate', 'malate', 'fumarate', 'succinate', 'glycogen',
   'trehalase', 'trehalose', 'hexokinase', 'phosphofructokinase', 'phosphoglycerate', 'glucose-6-phosphate',
   'nucleotidase', 'adenosine deaminase', 'thioesterase', 'acetylesterase', 'esterase', 'lipoxygenase', 'cyclooxygenase',
   'prostaglandin', 'dolichyl', 'oligosaccharyltransferase', 'phosphatidyl', 'deaminase',
   'phospholipase', 'lyase', 'hydratase', 'synthase', 'epimerase', 'mutarotase', 'isomerase', 'racemase',
   'glycerol-3-phosphate', 'coenzyme a', 'acyl-carrier', 'thiolase', 'transaldolase', 'phosphatase, acid',
   'malic enzyme', 'glutaminase', 'asparaginase', 'amidase', 'phosphorylase']),
 ('Membrane transport & ion homeostasis', 'NP',
  ['solute carrier', r'slc\d+', 'transporter', 'symporter', 'antiporter', 'exchanger', 'cation channel', 'anion channel',
   'ion channel', 'potassium channel', 'sodium channel', 'calcium channel', 'chloride channel', 'proton channel',
   'transient receptor potential', 'innexin', 'pannexin', 'gap junction', 'aquaporin', 'claudin', 'pmp-22',
   'epithelial membrane protein', 'cd225', 'dispanin', 'p-type atpase', 'polyamine-transporting atpase',
   'phospholipid-transporting atpase', r'na\+/k\+', 'v-type proton atpase', 'abc transporter', 'atp-binding cassette',
   'bestrophin', 'piezo', 'otopetrin', 'tweety', 'anoctamin', 'acetylcholine receptor subunit',
   'nicotinic acetylcholine receptor', 'glutamate receptor', 'gaba receptor', 'ligand-gated ion channel',
   'amiloride-sensitive', 'degenerin', 'acid-sensing', 'ryanodine', 'inositol 1,4,5-trisphosphate receptor',
   'mitochondrial import', 'translocase', 'cystinosin', 'copper uptake', 'zinc transporter', r'zip\d+', 'polycystin',
   'polycystic kidney disease', 'major facilitator', 'mitochondrial carrier', 'uncoupling protein',
   'sodium/potassium-transporting', 'calcium-transporting', 'proton-transporting', 'transporting atpase',
   'unc-93', 'unc93', 'spinster', 'permease', 'porin', 'channel']),
 ('Transcription factors & chromatin regulation', 'NP',
  ['zinc finger c2h2', 'c2h2', 'zinc finger protein', 'krueppel', 'kruppel', 'homeobox', 'homeodomain', 'myb', 'bzip',
   'basic-leucine zipper', 'bhlh', 'helix-loop-helix', 'forkhead', 'nuclear receptor', 'nuclear hormone receptor',
   'transcription factor', 'transcriptional', 'transcription initiation', r'sox\d', r'pax\d', 'ets', 'gata', 't-box',
   'hmg box', 'high mobility group', 'histone', 'chromatin', 'bromodomain', 'chromodomain', 'set domain',
   'histone-lysine', 'histone deacetylase', 'histone acetyltransferase', 'polycomb', 'mediator of rna polymerase',
   'tfii', 'rna polymerase ii', 'krab', 'at-rich interactive', 'arid', 'nucleoplasmin', 'cxxc', 'methyl-cpg',
   'dna methyltransferase', 'jumonji', 'lysine-specific demethylase', 'inhibitor of growth', 'b-cell lymphoma',
   'nuclear factor', 'phd finger', 'trithorax', 'enhancer factor', 'paired box', 'coactivator',
   'corepressor', 'sin3', 'mediator complex', 'enhancer of', 'swi/snf', 'ino80', 'nurf', 'nucleosome']),
 ('Translation & ribosome machinery', 'NP',
  ['ribosomal protein', 'ribosomal rna', 'ribosome', 'translation initiation', 'translation elongation',
   'elongation factor', 'eukaryotic initiation factor', r'eif\d', 'trna synthetase', 'trna ligase', 'aminoacyl-trna',
   'trna', 'release factor', 'ribosome biogenesis', 'nucleolar']),
 ('RNA processing & RNA-binding proteins', 'NP',
  ['rna-binding', 'rna binding', 'rna recognition motif', 'dead-box', 'dead/deah', 'rna helicase', 'splicing',
   'spliceosome', 'snrnp', 'lsm', 'exosome', 'polyadenylate', r'poly\(a\)', 'cap-binding', 'mrna', 'ribonuclease',
   'endoribonuclease', 'exoribonuclease', 'pumilio', 'kh domain', 'zinc finger ccch', 'ccch', 'nonsense-mediated',
   'exon junction', 'cleavage and polyadenylation', 'pseudouridine', 'rna methyltransferase', 'bicaudal',
   'ribonucleoprotein', 'snrna', 'nonsense transcripts', 'la-related', 'lupus la', 'cleavage stimulation',
   'rna polymerase i', 'rna polymerase iii', 'rrna', 'nuclear cap']),
 ('Protein turnover & ubiquitin-proteasome machinery', 'NP',
  ['ubiquitin', 'e3 ubiquitin', 'ubiquitin-protein ligase', 'ubiquitin-conjugating',
   'ubiquitin carboxyl-terminal hydrolase', 'deubiquitinase', 'proteasome', 'f-box', 'btb/poz', 'btb', 'kelch', 'cullin',
   'skp1', 'ring finger', 'ring-type', 'hect', 'u-box', 'sumo', 'nedd8', 'autophagy', r'atg\d+', 'sequestosome',
   'tripartite motif', r'trim\d+', 'anaphase-promoting', 'cell division cycle protein 20', 'cdh1']),
 ('Molecular chaperones & protein folding', 'NP',
  ['heat shock', r'hsp\d+', 'chaperon', 'dnaj', 'peptidyl-prolyl', 'cyclophilin', 'fk506-binding', 'fkbp', 'prefoldin',
   't-complex', 'protein disulfide-isomerase', 'calreticulin', 'calnexin', 'alpha-crystallin', 'hsp20', 'bag family',
   'stress-induced']),
 ('DNA replication, recombination & repair', 'NP',
  ['dna polymerase', 'dna ligase', 'dna helicase', 'dna repair', 'recq', r'rad\d+', r'mcm\d',
   'minichromosome maintenance', 'replication factor', 'replication protein a', 'proliferating cell nuclear antigen',
   'topoisomerase', 'excision repair', 'mismatch repair', 'exonuclease', 'flap endonuclease', 'telomerase', 'brca',
   'xrcc', 'ercc', 'origin recognition', 'cdc45', 'primase']),
 ('Motor proteins', 'NP', ['myosin', 'kinesin', 'dynein', 'dynactin']),
 ('Cytoskeletal structural proteins', 'NP',
  ['actin', 'tubulin', 'intermediate filament', 'spectrin', 'filamin', 'tropomyosin', 'troponin', 'cofilin', 'profilin',
   'gelsolin', 'villin', 'fascin', 'plastin', 'formin', 'arp2/3', 'ezrin', 'radixin', 'moesin', 'talin', 'vinculin',
   'paxillin', 'alpha-actinin', 'calponin', 'myophilin', 'septin', 'microtubule-associated', 'map7', 'katanin',
   'stathmin', 'cilia', 'ciliary', 'flagellar', 'axonemal', 'tektin', 'radial spoke', 'intraflagellar', 'centriole',
   'centrosom', 'kinetochore', 'lamin']),
 ('Intracellular trafficking & secretion', 'NP',
  [r'rab\d', r'rab-\d', r'arf\d', 'snare', 'syntaxin', 'synaptotagmin', 'vesicle', 'vacuolar', 'sorting nexin', 'escrt',
   r'vps\d+', 'clathrin', 'adaptin', r'ap-\d complex', 'copii', r'sec\d+', 'golgi', 'golgin', 'endosom', 'lysosom',
   'exocyst', 'dynamin', 'coatomer', 'tethering', 'annexin', 'copine', 'secretory carrier', 'denn domain', 'sft2',
   'mannose-6-phosphate receptor', 'tbc1 domain', 'rab gtpase-activating', 'arf-gap', 'arf gtpase-activating',
   'sar1', 'rab-like', 'rabgap', 'rab3', 'exocytosis', 'endocytosis', 'endocytic', 'transport protein particle',
   'trafficking', 'caveolin', 'flotillin', 'stomatin', 'syntaphilin', 'nuclear pore', 'nucleoporin', 'importin',
   'exportin', 'karyopherin', 'signal recognition particle', 'translocon', 'sec61', 'er-golgi']),
 ('Cell adhesion & extracellular matrix (non-immune)', 'NIP',
  ['collagen', 'laminin', 'fibronectin', 'fibrillin', 'von willebrand factor', 'vwa', 'vwd', 'vwc', 'cadherin',
   'protocadherin', 'integrin', 'thrombospondin', 'tenascin', 'nidogen', 'perlecan', 'agrin', 'papilin', 'matrilin',
   'cartilage', 'aggrecan', 'versican', 'hyalur', 'mucin', 'iggfc-binding', 'zonadhesin',
   'multiple epidermal growth factor', 'megf', 'egf-like', 'egf domain', 'cub domain', 'sushi', 'ccp',
   'leucine-rich repeat', 'immunoglobulin-like', 'immunoglobulin subtype', 'ig-like', 'fibronectin type', 'fn3',
   'neuroglian', 'neurexin', 'neuroligin', 'contactin', 'nectin', 'sidekick', 'titin', 'twitchin', 'plexin',
   'semaphorin', 'netrin', 'slit', 'robo', 'teneurin', 'serine-rich adhesin', 'dentin sialophosphoprotein',
   'trichohyalin', 'temptin', 'coagulation factor 5/8', 'discoidin', 'spondin', 'reelin', 'kielin', 'chordin',
   'extracellular matrix', 'proteoglycan', 'ig-h3', 'fasciclin', 'lactadherin', 'galactose-binding-like domain',
   'chitin binding', 'peritrophin', 'chitin-binding', 'cellulose/chitin-binding', r'zig-\d', 'nxpe', 'balbiani ring']),
 ('Signal transduction (incl. cell-surface receptors)', 'NIP',
  ['protein kinase', 'tyrosine kinase', 'tyrosine-protein kinase', 'serine/threonine-protein kinase',
   'serine-threonine/tyrosine-protein kinase', 'kinase domain', 'protein-tyrosine phosphatase',
   'tyrosine-protein phosphatase', 'protein phosphatase', 'dual specificity', 'g protein-coupled receptor',
   'g-protein coupled receptor', 'gpcr', '7tm', 'rhodopsin', 'guanylate cyclase', 'adenylate cyclase',
   'phosphodiesterase', 'phospholipase c', 'inositol', 'calmodulin', 'ef-hand', 'ef hand', 'calcium-binding',
   'calcyphosin', 'small gtpase', 'ras-', 'ras-related', 'rho', r'rac\d', 'cdc42', 'gtpase', 'gtp-binding', 'g-protein',
   'guanine nucleotide', 'dbl homology', 'arrestin', 'pleckstrin', 'sh2', '14-3-3', 'cytokine', 'cystine-knot',
   'tumour necrosis factor', 'tumor necrosis factor', 'tnf', 'tnfr', 'ngfr', 'interleukin', 'growth factor', 'tgf-beta',
   'bmp', 'wnt', 'frizzled', 'notch', 'hedgehog', 'smoothened', 'patched', 'jak', 'stat', 'smad', 'mapk',
   'mitogen-activated', 'akt', 'pi3k', 'phosphoinositide 3-kinase', 'mtor', 'ampk', 'camp-dependent', 'cgmp-dependent',
   'neuropeptide', 'hormone receptor', 'insulin', 'octopamine', 'serotonin', 'dopamine', 'muscarinic', 'metabotropic',
   'sterile alpha motif', 'sam domain', 'ankyrin repeat', 'regulator of g-protein', 'calcineurin',
   'low-density lipoprotein receptor', 'ephrin', 'eph receptor', 'receptor-type', 'receptor tyrosine', 'scaffold']),
]

PLACEHOLDER = re.compile(r'(domain protein$|domain domain protein$|^uncharacterized|^hypothetical|superfamily protein$)', re.I)


def compile_rules():
    out = []
    for cat, scope, kws in RULES:
        out.append((cat, scope, [(k, re.compile(bounded(k))) for k in kws]))
    return out


def consensus_mask(ag, contrast):
    return (ag[contrast + '_edgeR'] == ag[contrast + '_DESeq2']) & ag[contrast + '_edgeR'].isin(['Up', 'Down'])


def assign(ag, curated, rules):
    name = ag['Gene_Name'].fillna('').astype(str).str.lower()
    pan = ag['PANTHER_family'].fillna('').astype(str).str.lower()
    ipr = ag['InterPro_Accession_description'].fillna('').astype(str).str.lower()
    cats, evid, reas = [], [], []
    cur = curated.set_index('geneID') if curated is not None else None
    for i, gid in enumerate(ag['geneID']):
        if cur is not None and gid in cur.index:
            cats.append(cur.at[gid, 'Category']); evid.append('curated'); reas.append(cur.at[gid, 'Reason']); continue
        n, p, d = name.iat[i], pan.iat[i], ipr.iat[i]
        hit = None
        for cat, scope, kws in rules:
            fields = []
            if 'N' in scope: fields.append(n)
            if 'I' in scope: fields.append(d)
            if 'P' in scope: fields.append(p)
            txt = ' | '.join(fields)
            for k, rx in kws:
                if rx.search(txt):
                    hit = (cat, k, scope); break
            if hit: break
        if hit is None:
            cats.append(UNCLASSIFIED); evid.append(''); reas.append(''); continue
        cat, k, scope = hit
        in_name = bool(n) and not PLACEHOLDER.search(n) and rx_in(k, n)
        in_panther = bool(p) and rx_in(k, p)
        cats.append(cat)
        evid.append('name-level' if (in_name or in_panther) else 'domain-only')
        where = 'gene name' if in_name else 'PANTHER family' if in_panther else 'InterPro description' if rx_in(k, d) else 'gene name that names a domain'
        reas.append(f'keyword: {k} ({where})')
    return cats, evid, reas


def bounded(k):
    """Whole-word pattern; a keyword ending in a digit class may be followed by letters (rab-5b, hsp70a)."""
    tail = r'(?![0-9])' if k.endswith(r'\d') or k.endswith(r'\d+') else r'(?![a-z0-9])'
    return r'(?<![a-z0-9])' + k + tail


def rx_in(k, text):
    return re.search(bounded(k), text) is not None


def enrichment(cat_df, ag):
    """cat_df: geneID, Category of every tested gene; ag: All_genes with calls."""
    d = ag.set_index('geneID').loc[cat_df['geneID']]
    cats = [c for c in sorted(cat_df['Category'].unique()) if c != UNCLASSIFIED]
    catser = cat_df.set_index('geneID')['Category']
    N = len(cat_df); out = []
    for c in CONTRASTS:
        m = consensus_mask(d, c)
        for dn in ('Up', 'Down'):
            lst = (m & (d[c + '_edgeR'] == dn)).values; n = int(lst.sum())
            for cat in cats + [UNCLASSIFIED]:
                inc = (catser.values == cat)
                a = int((lst & inc).sum()); b = int((lst & ~inc).sum()); cc = int((~lst & inc).sum()); dd = int((~lst & ~inc).sum())
                OR, p = fisher_exact([[a, b], [cc, dd]])
                out.append(dict(contrast=c, dir=dn, n=n, cat=cat, k=a, pct=100 * a / n if n else 0.0,
                                bg=100 * inc.sum() / N, OR=OR, p=p))
    df = pd.DataFrame(out); df['q'] = np.nan
    mask = df['cat'] != UNCLASSIFIED
    df.loc[mask, 'q'] = multipletests(df.loc[mask, 'p'], method='fdr_bh')[1]
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--s1', required=True); ap.add_argument('--curated', default=None); ap.add_argument('--out', required=True)
    a = ap.parse_args()
    import os; os.makedirs(a.out, exist_ok=True)
    ag = pd.read_excel(a.s1, sheet_name='All_genes')
    ag = ag[ag['geneID'].notna()].reset_index(drop=True)
    deg = pd.Series(False, index=ag.index)
    for c in CONTRASTS: deg |= consensus_mask(ag, c)
    sub = ag
    print(f'{len(ag)} tested genes in All_genes; {int(deg.sum())} consensus DEGs in at least one exposure-vs-control contrast', file=sys.stderr)
    curated = pd.read_csv(a.curated) if a.curated else None
    rules = compile_rules()
    cats, evid, reas = assign(sub, curated, rules)
    res = pd.DataFrame({'geneID': sub['geneID'], 'Gene_Name': sub['Gene_Name'], 'Category': cats,
                        'Category_evidence': evid, 'Category_reason': reas})
    res.to_csv(os.path.join(a.out, 'Category_assignments.csv'), index=False)
    print(res['Category'].value_counts().to_string(), file=sys.stderr)
    enr = enrichment(res[['geneID', 'Category']], ag)
    enr.to_csv(os.path.join(a.out, 'Category_enrichment.csv'), index=False)
    pd.DataFrame([dict(priority=i + 1, category=c, scope=s, keywords='; '.join(k)) for i, (c, s, k) in enumerate(RULES)]) \
        .to_csv(os.path.join(a.out, 'Category_rules.csv'), index=False)
    print('written to', a.out, file=sys.stderr)


if __name__ == '__main__':
    main()
