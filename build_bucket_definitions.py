"""
Extracts the branch / level-4 bucket / level-5 sub-bucket taxonomy of the
GO Location Hierarchy project into one structured JSON file, sourced from
README.md prose (lines ~381-855) and cross-checked against the exact key
strings used in output/location_primary_assignment.csv.

Output: bucket_definitions.json
Consumed by Layer 4 (Explanation) of the protein-dendrogram pipeline, which
looks up the branch/level4/level5 path for each leaf in a rendered tree and
pulls its short definition into the LLM prompt instead of dumping the whole
1,160-line README.

Keys match location_primary_assignment.csv's `native_branch`, `level4_key`,
`level5_key` columns exactly (verified against the live CSV, 2026-08-17).
"""
import json

BRANCHES = {
    "CAS": {
        "full_name": "cellular anatomical structure",
        "go_root": "GO:0110165",
        "term_count": 1944,
        "definition": (
            "Native is_a children of cellular_component describing physical cell "
            "structures/regions (not protein complexes, not virion parts). Reuses "
            "the project's original 5-zone scheme: Intracellular, Boundary, "
            "Extracellular, plus the compound CellProjection and CellJunction "
            "categories for whole structures that span all 3 zones internally, "
            "plus an Unresolved catch-all."
        ),
    },
    "PCC": {
        "full_name": "protein-containing complex",
        "go_root": "GO:0032991",
        "term_count": 2081,
        "definition": (
            "Native is_a children of cellular_component describing multi-subunit "
            "protein complexes (ribosomes, receptor complexes, enzyme complexes, "
            "etc.) rather than physical cell regions. Classified into a "
            "complex-specific 9-bucket vocabulary collapsing a finer 28-bin "
            "location analysis, by WHERE the complex is located, not by what it "
            "does."
        ),
    },
    "VC": {
        "full_name": "virion component",
        "go_root": "GO:0044423",
        "term_count": 51,
        "definition": (
            "Native is_a children of cellular_component describing physical parts "
            "of a virus particle (virion), grouped by radial virion anatomy "
            "inside-out: Nucleocapsid/Core, Capsid, Tegument, Envelope/Membrane, "
            "Tail apparatus."
        ),
    },
}

# Level-4 buckets, keyed by (branch, level4_key) matching location_primary_assignment.csv
LEVEL4 = {
    ("CAS", "Intracellular"): {
        "display_name": "Intracellular",
        "go_anchor": "GO:0005622",
        "term_count": 1016,
        "definition": "Inside the cell -- cytoplasm and organelles.",
    },
    ("CAS", "Boundary"): {
        "display_name": "Boundary",
        "go_anchor": "GO:0071944",
        "term_count": 161,
        "definition": "The plasma membrane itself, or structures directly attached to it.",
    },
    ("CAS", "Extracellular"): {
        "display_name": "Extracellular",
        "go_anchor": "GO:0005576",
        "term_count": 167,
        "definition": "Outside the outermost cell surface.",
    },
    ("CAS", "CellProjection"): {
        "display_name": "Cell Projection",
        "go_anchor": "GO:0042995",
        "term_count": 184,
        "definition": (
            "Whole self-contained protrusions (axon, cilium, microvillus, "
            "flagellum...) that internally span all 3 zones, so no single zone "
            "applies to the whole structure. Terms naming a specific PART of a "
            "projection (e.g. 'axon cytoplasm') resolve to Intracellular/"
            "Boundary/Extracellular instead via their own part_of edge -- this "
            "bucket is reserved for the undifferentiated whole structure."
        ),
    },
    ("CAS", "CellJunction"): {
        "display_name": "Cell Junction",
        "go_anchor": "GO:0030054",
        "term_count": 89,
        "definition": (
            "Whole multi-cell interface structures (synapse, desmosome, tight "
            "junction, gap junction...) -- also compound, also spans multiple "
            "zones, so no single zone applies to the whole structure."
        ),
    },
    ("CAS", "CellJunction+CellProjection"): {
        "display_name": "Combined cell junction / cell projection",
        "go_anchor": None,
        "term_count": 27,
        "definition": (
            "Small compound bucket for whole structures that legitimately "
            "straddle a cell junction AND a cell projection at once (e.g. "
            "presynaptic boutons, dendritic spines) rather than sitting cleanly "
            "in one of the two."
        ),
    },
    ("CAS", "Unresolved"): {
        "display_name": "Unresolved",
        "go_anchor": None,
        "term_count": 299,
        "definition": (
            "Catch-all for CAS terms with no zone signal from the is_a/part_of "
            "ancestor walk. Heterogeneous for many different reasons (host-"
            "pathogen interface terms, generic membrane/organelle terms, fungal "
            "growth structures, viral factories, and more) -- not one theme, "
            "kept as its own bucket rather than guessed."
        ),
    },
    ("PCC", "Nucleus"): {
        "display_name": "Nucleus",
        "go_anchor": None,
        "term_count": 403,
        "definition": "Protein complexes located in the nucleus (e.g. DNA repair, transcription, chromatin complexes).",
    },
    ("PCC", "Cytoplasm"): {
        "display_name": "Cytoplasm",
        "go_anchor": None,
        "term_count": 319,
        "definition": "Protein complexes located generically in the cytoplasm/cytosol.",
    },
    ("PCC", "PlasmaMembrane"): {
        "display_name": "Plasma membrane",
        "go_anchor": None,
        "term_count": 298,
        "definition": "Protein complexes located at the plasma membrane (receptor complexes, ion channels, transporters...).",
    },
    ("PCC", "Extracellular"): {
        "display_name": "Extracellular",
        "go_anchor": None,
        "term_count": 105,
        "definition": "Protein complexes located outside the cell (secreted/extracellular matrix complexes).",
    },
    ("PCC", "ER_Golgi_Vesicular"): {
        "display_name": "ER / Golgi / vesicular",
        "go_anchor": None,
        "term_count": 94,
        "definition": "Protein complexes located in the endoplasmic reticulum, Golgi apparatus, or vesicular trafficking system.",
    },
    ("PCC", "Mitochondrion_Plastid"): {
        "display_name": "Mitochondrion / plastid",
        "go_anchor": None,
        "term_count": 82,
        "definition": "Protein complexes located in mitochondria or plastids (chloroplasts etc.).",
    },
    ("PCC", "Cytoskeleton"): {
        "display_name": "Cytoskeleton",
        "go_anchor": None,
        "term_count": 81,
        "definition": "Protein complexes that are part of the cytoskeleton (microtubule, actin, intermediate filament complexes).",
    },
    ("PCC", "CellJunction"): {
        "display_name": "Cell junction",
        "go_anchor": None,
        "term_count": 4,
        "definition": "Protein complexes located at a cell junction.",
    },
    ("PCC", "VirusHost"): {
        "display_name": "Virus / Host",
        "go_anchor": None,
        "term_count": 3,
        "definition": "Protein complexes tagged as viral/virion components or host cellular machinery hijacked by a virus.",
    },
    ("PCC", "Unresolved"): {
        "display_name": "Unresolved",
        "go_anchor": None,
        "term_count": 691,
        "definition": (
            "PCC branch catch-all -- includes both the true UNRESOLVED bin and "
            "the 'Membrane (generic/unassigned)' bin from the 28-bin complex-"
            "location scheme. Carries no location signal by definition, so its "
            "level-5 split below is organized by complex FUNCTION/IDENTITY "
            "instead of location."
        ),
    },
    ("VC", "NucleocapsidCore"): {
        "display_name": "Nucleocapsid / Core",
        "go_anchor": None,
        "term_count": 2,
        "definition": "Virion's innermost structure -- the nucleic acid genome packaged with its immediate protein shell.",
    },
    ("VC", "Capsid"): {
        "display_name": "Capsid",
        "go_anchor": None,
        "term_count": 36,
        "definition": "The protein shell enclosing the viral genome/nucleocapsid.",
    },
    ("VC", "Tegument"): {
        "display_name": "Tegument",
        "go_anchor": None,
        "term_count": 1,
        "definition": "The protein layer between capsid and envelope, found in herpesvirus-type virions.",
    },
    ("VC", "EnvelopeMembrane"): {
        "display_name": "Envelope / Membrane",
        "go_anchor": None,
        "term_count": 4,
        "definition": "The lipid-bilayer outer coat of an enveloped virion (viral membrane + virion membrane terms combined).",
    },
    ("VC", "TailApparatus"): {
        "display_name": "Tail apparatus",
        "go_anchor": None,
        "term_count": 7,
        "definition": "The tail structure used by tailed bacteriophages to attach to and inject genetic material into a host cell.",
    },
}

# Level-5 sub-buckets, keyed by (branch, level4_key, level5_key)
LEVEL5 = {
    # --- CAS::CellJunction (89 terms, 10 sub-buckets) ---
    ("CAS", "CellJunction", "Synapse"): {"count": 50, "examples": "glutamatergic synapse, postsynaptic density, neuromuscular junction, presynaptic active zone", "definition": "Chemical/electrical synaptic junctions between neurons or between neuron and effector, including the neuromuscular junction."},
    ("CAS", "CellJunction", "Unresolved"): {"count": 8, "examples": "cell-cell junction, apical junction complex, peg and socket contact, flagellum attachment zone", "definition": "Junction terms with no clean sub-bucket home."},
    ("CAS", "CellJunction", "TightSeptateJunction"): {"count": 7, "examples": "tight junction, septate junction, bicellular/tricellular tight junction", "definition": "Occluding junctions that seal the space between adjacent cells (tight junctions in vertebrates, septate junctions in invertebrates)."},
    ("CAS", "CellJunction", "Desmosome"): {"count": 5, "examples": "desmosome, hemidesmosome, inner/outer dense plaque of desmosome", "definition": "Spot-weld adhesive junctions anchored to intermediate filaments."},
    ("CAS", "CellJunction", "AdherensJunction"): {"count": 5, "examples": "adherens junction, fascia adherens, zonula adherens, spot adherens junction", "definition": "Cadherin-based adhesive junctions anchored to the actin cytoskeleton."},
    ("CAS", "CellJunction", "CellSubstrateJunction"): {"count": 4, "examples": "focal adhesion, cell-substrate junction, apical/basal ectoplasmic specialization", "definition": "Junctions anchoring a cell to the extracellular matrix/substrate rather than to another cell."},
    ("CAS", "CellJunction", "DiaphragmFiltration"): {"count": 3, "examples": "nephrocyte diaphragm, filtration diaphragm, slit diaphragm", "definition": "Thin filtration-barrier junctions found in kidney podocytes and analogous filtering cells."},
    ("CAS", "CellJunction", "Plasmodesma"): {"count": 3, "examples": "plasmodesma, primary/secondary plasmodesma", "definition": "Plant-specific channels connecting the cytoplasm of adjacent plant cells."},
    ("CAS", "CellJunction", "AnchoringOther"): {"count": 3, "examples": "anchoring junction, intercalated disc, paranodal junction", "definition": "Other anchoring-type junctions not covered by the more specific sub-buckets."},
    ("CAS", "CellJunction", "GapJunction"): {"count": 1, "examples": "gap junction", "definition": "Channel-forming junction allowing direct cytoplasmic communication between adjacent cells."},

    # --- CAS::CellProjection (184 terms, 16 + shared Unresolved) ---
    ("CAS", "CellProjection", "Dendrite"): {"count": 25, "examples": "dendrite, dendritic shaft, dendrite terminus, dendriole", "definition": "Neuronal input-receiving projections."},
    ("CAS", "CellProjection", "Axon"): {"count": 22, "examples": "axon, node of Ranvier, internode/paranode region of axon", "definition": "Neuronal output projections and their specialized sub-regions."},
    ("CAS", "CellProjection", "ProtistFlagellarApparatus"): {"count": 20, "examples": "sperm flagellum, left/right anterior flagellum, posteriolateral flagellum", "definition": "Eukaryotic (protist/sperm) flagellar structures, distinct from bacterial flagella."},
    ("CAS", "CellProjection", "Cilium"): {"count": 17, "examples": "cilium, ciliary pocket, motile cilium, ciliary transition zone", "definition": "Microtubule-based cilia, motile and non-motile (sensory)."},
    ("CAS", "CellProjection", "ProkaryoticFlagellum"): {"count": 17, "examples": "bacterial-type flagellum, filament, filament cap, hook-filament junction", "definition": "Bacterial flagellar motility apparatus, structurally unrelated to eukaryotic cilia/flagella."},
    ("CAS", "CellProjection", "PlantProjection"): {"count": 13, "examples": "root hair, root hair tip, haustorium, arbuscule", "definition": "Plant- and fungal-symbiosis-specific cell projections."},
    ("CAS", "CellProjection", "ActinBasedProtrusion"): {"count": 12, "examples": "mating projection (base), ruffle, uropod", "definition": "Actin-driven membrane protrusions for motility, mating, or migration."},
    ("CAS", "CellProjection", "PhotoreceptorOuterSegment"): {"count": 11, "examples": "photoreceptor outer segment, rhabdomere, connecting cilium", "definition": "The light-sensing ciliary projection of retinal photoreceptor cells."},
    ("CAS", "CellProjection", "GrowthCone"): {"count": 9, "examples": "growth cone, dendritic/axonal growth cone, growth cone leading edge", "definition": "The motile tip structure that guides axon/dendrite outgrowth."},
    ("CAS", "CellProjection", "GlialProjection"): {"count": 7, "examples": "glial cell projection, capitate projection, astrocyte end-foot", "definition": "Projections of glial (non-neuronal) cells."},
    ("CAS", "CellProjection", "Sperm"): {"count": 6, "examples": "sperm fibrous sheath, midpiece, mitochondrial sheath, annulus", "definition": "Sperm-tail-specific projection structures (distinct from the flagellar apparatus itself)."},
    ("CAS", "CellProjection", "NeuronProjectionGeneric"): {"count": 6, "examples": "neuron projection, varicosity, projection terminus/branch point", "definition": "Generic/unspecified neuronal projection terms not assignable to axon or dendrite specifically."},
    ("CAS", "CellProjection", "Pilus"): {"count": 5, "examples": "pilus, pilus shaft, pilus tip, type IV pilus", "definition": "Bacterial surface filaments used for adhesion, conjugation, or motility."},
    ("CAS", "CellProjection", "Unresolved"): {"count": 5, "examples": "muscle cell projection, cell hair, plasma membrane bounded cell projection, telopode", "definition": "Shared fallback for cell-projection terms with no clean specific home."},
    ("CAS", "CellProjection", "PhotoreceptorSynapticTerminal"): {"count": 4, "examples": "rod spherule, telodendria, cone/rod telodendria", "definition": "The synaptic-output terminal structures of retinal photoreceptors."},
    ("CAS", "CellProjection", "StereociliaTipLink"): {"count": 3, "examples": "stereocilia tip-link density, upper/lower tip-link density", "definition": "Molecular tip-link structures connecting adjacent stereocilia in inner-ear hair cells."},
    ("CAS", "CellProjection", "Podocyte"): {"count": 2, "examples": "podocyte foot, podocyte primary projection", "definition": "Foot-process projections of kidney podocyte cells."},

    # --- CAS::Intracellular (1016 terms, 16 sub-buckets) ---
    ("CAS", "Intracellular", "IntracellularVesicle"): {"count": 218, "examples": "acrosomal vesicle, acrosomal/inner/outer acrosomal membrane", "definition": "Membrane-bound intracellular vesicles of all kinds."},
    ("CAS", "Intracellular", "Miscellaneous"): {"count": 212, "examples": "astral microtubule, organellar ribosome, phagophore assembly site, kinetochore", "definition": "Intracellular structures not fitting the other 15 named sub-buckets."},
    ("CAS", "Intracellular", "Cytoskeleton"): {"count": 160, "examples": "pericentriolar material, microtubule organizing center, outer dense fiber, stress fiber", "definition": "Cytoskeletal structures (microtubule/actin/intermediate-filament associated) located intracellularly."},
    ("CAS", "Intracellular", "Chromosome"): {"count": 62, "examples": "nuclear/mitochondrial chromosome, centromeric region, condensed chromosome", "definition": "Chromosome structures and their sub-regions."},
    ("CAS", "Intracellular", "Plastid"): {"count": 60, "examples": "amyloplast, chloroplast, chromoplast, etioplast", "definition": "Plant/algal plastid organelles."},
    ("CAS", "Intracellular", "Vacuole"): {"count": 54, "examples": "storage/lytic/fungal-type/plant-type vacuole", "definition": "Vacuolar organelles across taxa (plant, fungal, protist)."},
    ("CAS", "Intracellular", "Nucleus"): {"count": 51, "examples": "retrotransposon nucleocapsid, male/female germ cell nucleus, female pronucleus", "definition": "Nuclear structures and specialized nucleus variants."},
    ("CAS", "Intracellular", "EndoplasmicReticulum"): {"count": 41, "examples": "endoplasmic reticulum, ER lumen/membrane, smooth ER", "definition": "Endoplasmic reticulum and its sub-compartments."},
    ("CAS", "Intracellular", "GolgiApparatus"): {"count": 31, "examples": "Golgi cis/trans cisterna, Golgi membrane, Golgi apparatus", "definition": "Golgi apparatus and its sub-compartments."},
    ("CAS", "Intracellular", "Cytoplasm"): {"count": 21, "examples": "cytoplasm, cytosol, sarcoplasm, plasma membrane bounded cell projection cytoplasm", "definition": "Cytoplasm 'as a place' -- kept as its own bucket rather than a catchall, on user request."},
    ("CAS", "Intracellular", "Microbody"): {"count": 21, "examples": "peroxisome, peroxisomal membrane, extrinsic component of intraperoxisomal membrane", "definition": "Peroxisomes and related microbody organelles."},
    ("CAS", "Intracellular", "Mitochondrion"): {"count": 20, "examples": "mitochondrion, mitochondrial envelope/outer/inner membrane", "definition": "Mitochondria and their sub-compartments."},
    ("CAS", "Intracellular", "ContractileMuscleFiber"): {"count": 17, "examples": "striated muscle myosin thick filament, C zone, myofibril, sarcomere", "definition": "Muscle contractile apparatus structures."},
    ("CAS", "Intracellular", "Spindle"): {"count": 16, "examples": "spindle pole, spindle, polar/kinetochore microtubule", "definition": "Mitotic/meiotic spindle apparatus structures."},
    ("CAS", "Intracellular", "RibonucleoproteinGranule"): {"count": 16, "examples": "P-body, cytoplasmic stress granule, chromatoid body", "definition": "Membraneless RNA-protein granules."},
    ("CAS", "Intracellular", "Thylakoid"): {"count": 16, "examples": "granal stacked thylakoid, chloroplast stromal/thylakoid, thylakoid", "definition": "Thylakoid membrane structures within plastids."},

    # --- CAS::Boundary (161 terms, 10 sub-buckets) ---
    ("CAS", "Boundary", "CellCortex"): {"count": 28, "examples": "cell cortex, actin cap, actin cortical patch, cortical cytoskeleton, cortical ER", "definition": "The cortical cytoskeletal/membrane-proximal layer just beneath the plasma membrane (cortical ER folded in here by location/proximity)."},
    ("CAS", "Boundary", "Synapse"): {"count": 25, "examples": "immunological synapse, presynaptic periactive zone, pre-/postsynaptic membrane", "definition": "Synaptic-membrane terms (pre/post/generic merged as one bucket rather than split by side)."},
    ("CAS", "Boundary", "ContractileRingSeptin"): {"count": 20, "examples": "cellular bud neck contractile/septin ring, actomyosin contractile ring", "definition": "Membrane-associated contractile-ring and septin-ring structures involved in cell division."},
    ("CAS", "Boundary", "PlasmaMembranePolarityRegion"): {"count": 19, "examples": "external/cytoplasmic side of plasma membrane, basal/basolateral plasma membrane", "definition": "Polarized sub-regions or faces of the plasma membrane."},
    ("CAS", "Boundary", "CellProjectionMembrane"): {"count": 17, "examples": "axolemma, cell projection membrane, leading/trailing edge membrane, dendritic spine membrane", "definition": "Membrane specifically covering a cell projection (dendritic spine membrane kept here rather than moved to Synapse)."},
    ("CAS", "Boundary", "PlasmaMembraneGeneric"): {"count": 13, "examples": "plasma membrane, plasmodesmatal plasma membrane, T-tubule, cellular bud membrane", "definition": "Generic/unqualified plasma membrane terms."},
    ("CAS", "Boundary", "PhagocyticEndocyticMembrane"): {"count": 12, "examples": "phagocytic cup, caveola, cytostome, cytoproct", "definition": "Membrane structures specialized for phagocytosis/endocytosis."},
    ("CAS", "Boundary", "Miscellaneous"): {"count": 10, "examples": "cornified envelope, plasmodesmatal desmotubule/cytoplasmic sleeve, cuticular plate", "definition": "Boundary-region structures not fitting the other 9 sub-buckets."},
    ("CAS", "Boundary", "CiliaPhotoreceptorMembrane"): {"count": 9, "examples": "ciliary pocket membrane, rhabdomere (microvillus) membrane, photoreceptor outer segment membrane", "definition": "Membrane covering ciliary and photoreceptor projection structures."},
    ("CAS", "Boundary", "CleavageFurrow"): {"count": 5, "examples": "cleavage furrow, cleavage furrow rim/leading edge, cellularization cleavage furrow", "definition": "Membrane structures of the cell-division cleavage furrow."},
    ("CAS", "Boundary", "MicrovillusBrushBorder"): {"count": 3, "examples": "brush border membrane, microvillus membrane, stereocilium membrane", "definition": "Membrane covering microvillar/brush-border projections."},

    # --- CAS::Extracellular (167 terms, 17 sub-buckets) ---
    ("CAS", "Extracellular", "CellWall"): {"count": 19, "examples": "cell wall, Gram-positive/-negative-bacterium-type cell wall, peptidoglycan-based cell wall, cellular bud scar", "definition": "Single-layer bacterial/fungal/plant cell wall structures."},
    ("CAS", "Extracellular", "PeriplasmOuterMembrane"): {"count": 17, "examples": "cell outer membrane, cell wall-bounded periplasmic space, external/periplasmic side of cell outer membrane", "definition": "Gram-negative-bacterium double-membrane-plus-periplasm system, kept separate from CellWall as an architecturally distinct structure."},
    ("CAS", "Extracellular", "BasementMembraneInterstitialMatrix"): {"count": 16, "examples": "basement membrane, interstitial matrix, extracellular matrix, glycoprotein network, elastic fiber", "definition": "General extracellular matrix and basement-membrane structures."},
    ("CAS", "Extracellular", "ExtracellularVesicle"): {"count": 15, "examples": "extracellular exosome, extracellular organelle, bacterial outer membrane vesicle", "definition": "Vesicles released outside the cell."},
    ("CAS", "Extracellular", "ReproductiveEggCoat"): {"count": 13, "examples": "egg coat, hyaline layer, apical lamina of hyaline layer, female germline ring canal outer/inner rim", "definition": "Egg/oocyte coat and related reproductive extracellular structures."},
    ("CAS", "Extracellular", "PollenWallLayer"): {"count": 13, "examples": "pollen wall, exine, ectexine, foot layer, endexine, Ubisch body", "definition": "Pollen-grain wall layers and associated anther-wall structures involved in pollen-coat formation."},
    ("CAS", "Extracellular", "CollagenFiberNetwork"): {"count": 11, "examples": "microfibril, cellulose microfibril, fibronectin fibril, fibrillar collagen complex, hyaluranon cable", "definition": "Extracellular fibrillar/network structures (collagen, fibronectin, cellulose)."},
    ("CAS", "Extracellular", "CuticleECM"): {"count": 10, "examples": "cuticular extracellular matrix, epicuticle/cortical layer of collagen and cuticulin-based cuticle ECM", "definition": "Cuticle-associated extracellular matrix structures."},
    ("CAS", "Extracellular", "SporeWall"): {"count": 9, "examples": "ascospore wall, spore wall, dityrosine/chitosan/inner layer of spore wall", "definition": "Fungal/protist spore wall layers, kept split from bacterial endospore structures despite the shared name."},
    ("CAS", "Extracellular", "SynapticPerineuronalECM"): {"count": 7, "examples": "synaptic cleft, perineuronal net, interphotoreceptor matrix, perisynaptic extracellular matrix", "definition": "Extracellular matrix specific to synaptic/neuronal contexts."},
    ("CAS", "Extracellular", "BacterialEndospore"): {"count": 7, "examples": "endospore coat, exosporium, endospore cortex, outer endospore membrane", "definition": "Bacterial endospore structures, biologically unrelated to fungal spore walls despite the shared 'spore' naming."},
    ("CAS", "Extracellular", "Miscellaneous"): {"count": 6, "examples": "extraorganismal space, external encapsulating structure, columella, trichocyst", "definition": "Extracellular structures not fitting the other 16 sub-buckets."},
    ("CAS", "Extracellular", "BiofilmMatrix"): {"count": 6, "examples": "biofilm matrix, bacterial/fungal biofilm matrix, cellulosome, bacterial biofilm matrix surface", "definition": "Microbial biofilm matrix structures."},
    ("CAS", "Extracellular", "Glycocalyx"): {"count": 5, "examples": "glycocalyx, stereocilium coat, sperm/vascular endothelial/platelet glycocalyx", "definition": "Cell-surface carbohydrate-rich coat structures."},
    ("CAS", "Extracellular", "PlantCellWallPolymer"): {"count": 5, "examples": "apoplast, pectic matrix, hemicellulose/lignin/suberin network", "definition": "Plant cell-wall polymer networks distinct from the primary cell-wall structure."},
    ("CAS", "Extracellular", "PlantVascularSieve"): {"count": 5, "examples": "sieve area, sieve plate, compound/simple sieve plate, perforation plate", "definition": "Plant vascular sieve-tube structures."},
    ("CAS", "Extracellular", "MucusLayer"): {"count": 3, "examples": "mucus layer, inner mucus layer, outer mucus layer", "definition": "Mucus-layer extracellular structures."},

    # --- CAS::CellJunction+CellProjection (27 terms, 2 sub-buckets) ---
    ("CAS", "CellJunction+CellProjection", "SynapticBouton"): {"count": 20, "examples": "terminal bouton, type I/II/Ib/Is/III terminal bouton, calyx of Held, cone cell pedicle, hippocampal mossy fiber expansion, C/F/S bouton", "definition": "Presynaptic bouton-type terminal structures that straddle a cell junction and cell projection."},
    ("CAS", "CellJunction+CellProjection", "DendriticSpine"): {"count": 7, "examples": "dendritic spine, dendritic spine neck/head/origin, spine apparatus (+ membrane), thorny excrescence", "definition": "Postsynaptic dendritic-spine structures that straddle a cell junction and cell projection."},

    # --- CAS::Unresolved (299 terms, 18 sub-buckets) ---
    ("CAS", "Unresolved", "HostPathogenInterface"): {"count": 105, "examples": "host cell nucleus, host caveola, pathogen-containing vacuole, symbiont-containing vacuole, host cell Golgi apparatus", "definition": "Host-pathogen/host-symbiont interaction structures ('host cell X', 'pathogen-containing X', 'symbiont-containing X') -- outside the normal cell-zone vocabulary rather than genuinely ambiguous."},
    ("CAS", "Unresolved", "GenericMembraneOrganelle"): {"count": 26, "examples": "membrane, organelle, vesicle, organelle lumen, membrane-bounded/membraneless organelle, side of membrane", "definition": "Generic/unqualified membrane or organelle terms too non-specific for any zone."},
    ("CAS", "Unresolved", "Miscellaneous"): {"count": 23, "examples": "cnida, cytoophidium, tuft, basal labyrinth, brush border, photoreceptor inner segment, meisosome", "definition": "Structures not fitting the other 17 sub-buckets."},
    ("CAS", "Unresolved", "FungalGrowth"): {"count": 21, "examples": "cell septum (division/primary/secondary/dolipore), hyphal tip, germ tube, prospore membrane, ascus membrane, eisosome", "definition": "Fungal growth and sporulation structures."},
    ("CAS", "Unresolved", "ViralFactory"): {"count": 17, "examples": "viral factory (cytoplasmic/nuclear/spherule/tube variants), viroplasm, virogenic stroma, viral replication complex", "definition": "Virus-induced intracellular replication-factory structures."},
    ("CAS", "Unresolved", "MyelinNeuronal"): {"count": 16, "examples": "myelin sheath, compact myelin, Schmidt-Lanterman incisure, mesaxon, neuronal cell body, perikaryon, tanycyte portions", "definition": "Myelin and generic neuronal cell-body structures."},
    ("CAS", "Unresolved", "CellSurfacePolarity"): {"count": 14, "examples": "cell surface, cell leading/trailing edge, apical/basal/basolateral part of cell, cell body", "definition": "Generic cell-surface and polarity-region terms."},
    ("CAS", "Unresolved", "MembraneContactSite"): {"count": 13, "examples": "organelle membrane contact site, mitochondria-associated ER membrane contact site, ER-lysosome/ER-endosome contact site", "definition": "Inter-organelle membrane contact-site structures."},
    ("CAS", "Unresolved", "ApicomplexanParasite"): {"count": 12, "examples": "apical complex, rhoptry, rhoptry membrane/lumen/neck, Maurer's cleft, polar ring of apical complex, pellicle", "definition": "Apicomplexan parasite (e.g. Plasmodium, Toxoplasma) invasion-apparatus structures."},
    ("CAS", "Unresolved", "BudTipPolarity"): {"count": 12, "examples": "cellular bud, cellular bud tip/neck, cell pole, growing/non-growing cell tip, site of polarized growth", "definition": "Budding-yeast and polarized-growth structures."},
    ("CAS", "Unresolved", "Dinoflagellate"): {"count": 10, "examples": "dinoflagellate cingulum, sulcus, epicone, hypocone, apex, antapex, apical/antapical horn, apical groove", "definition": "Dinoflagellate-specific cell-surface anatomical regions."},
    ("CAS", "Unresolved", "SupramolecularComplex"): {"count": 6, "examples": "supramolecular complex/polymer/fiber, complex of collagen trimers, complex of network-forming collagens, myosin filament", "definition": "Supramolecular fiber/polymer assemblies without a clear zone."},
    ("CAS", "Unresolved", "CellDivision"): {"count": 5, "examples": "midbody, Flemming body, contractile ring, cell division site, incipient cellular bud site", "definition": "Cell-division apparatus structures without a clear single zone."},
    ("CAS", "Unresolved", "ZoneAnchorSelfRef"): {"count": 5, "examples": "extracellular region, intracellular anatomical structure, cell junction, cell projection, cell periphery", "definition": "The 5 native GO terms that anchor the CAS zone scheme itself -- fall through to Unresolved because a term cannot be its own ancestor, not because they are ambiguous."},
    ("CAS", "Unresolved", "Stereocilia"): {"count": 4, "examples": "stereocilia coupling/tip/ankle link, stereocilium bundle", "definition": "Inner-ear stereocilia linkage structures."},
    ("CAS", "Unresolved", "RingCanal"): {"count": 4, "examples": "male/female germline ring canal, germline ring canal, somatic ring canal", "definition": "Germline ring-canal structures connecting cells during development."},
    ("CAS", "Unresolved", "SpermHeadStructure"): {"count": 4, "examples": "sperm head, concave side of sperm head, sperm individualization complex, sperm head-tail coupling apparatus", "definition": "Sperm head structures (renamed from 'Sperm' to avoid colliding with the CellProjection::Sperm sub-bucket)."},
    ("CAS", "Unresolved", "OuterHairCell"): {"count": 2, "examples": "basal pole of outer hair cell, lateral wall of outer hair cell", "definition": "Inner-ear outer hair cell regional structures."},

    # --- PCC::Unresolved (691 terms, 17 sub-buckets, by complex function not location) ---
    ("PCC", "Unresolved", "MetabolicEnzymeComplex"): {"count": 119, "examples": "Metabolic enzyme complex", "definition": "Multi-subunit metabolic enzyme complexes with no clear single location signal."},
    ("PCC", "Unresolved", "SpeciesSpecificNamedComplex"): {"count": 76, "examples": "Species-specific named complex", "definition": "Complexes named for a specific species/system rather than a generic function class."},
    ("PCC", "Unresolved", "KinasePhosphatase"): {"count": 71, "examples": "Kinase/phosphatase complex", "definition": "Kinase and phosphatase enzyme complexes."},
    ("PCC", "Unresolved", "TranslationRibosomeRNAProcessing"): {"count": 64, "examples": "Ribosome / translation / RNA-processing complex", "definition": "Ribosomal, translation-machinery, and RNA-processing complexes."},
    ("PCC", "Unresolved", "SignalingCellDeathAdaptor"): {"count": 51, "examples": "Signaling / cell-death adaptor complex", "definition": "Signal-transduction and apoptosis-adaptor complexes."},
    ("PCC", "Unresolved", "ReplicationRepairRecombination"): {"count": 47, "examples": "DNA replication/repair/recombination complex", "definition": "DNA replication, repair, and recombination machinery complexes."},
    ("PCC", "Unresolved", "UbiquitinProteasome"): {"count": 46, "examples": "Ubiquitin-proteasome system complex", "definition": "Ubiquitin-ligase and proteasome-system complexes (e.g. GID complex, despite its generic name, groups here as a yeast E3 ubiquitin ligase)."},
    ("PCC", "Unresolved", "ReceptorComplex"): {"count": 43, "examples": "Cell-surface / soluble receptor complex", "definition": "Cell-surface and soluble receptor complexes."},
    ("PCC", "Unresolved", "ChannelTransporterATPase"): {"count": 44, "examples": "Ion channel / transporter / ATPase complex", "definition": "Ion channel, transporter, and ATPase complexes."},
    ("PCC", "Unresolved", "TranscriptionRegulation"): {"count": 33, "examples": "Transcription regulation complex", "definition": "Transcription-factor and transcription-regulation complexes."},
    ("PCC", "Unresolved", "ProteolysisPeptidaseInhibitor"): {"count": 28, "examples": "Peptidase / protease inhibitor complex", "definition": "Peptidase and protease-inhibitor complexes."},
    ("PCC", "Unresolved", "VesicleTraffickingSorting"): {"count": 23, "examples": "Vesicle trafficking/sorting complex", "definition": "Vesicle trafficking and sorting machinery complexes."},
    ("PCC", "Unresolved", "CellAdhesionECMStructural"): {"count": 20, "examples": "Cell adhesion / ECM structural complex", "definition": "Cell-adhesion and extracellular-matrix structural complexes."},
    ("PCC", "Unresolved", "SecretionTransportSystem"): {"count": 10, "examples": "Bacterial secretion/transport system complex", "definition": "Bacterial secretion and transport system complexes."},
    ("PCC", "Unresolved", "HostPathogenViralComplex"): {"count": 7, "examples": "Host-pathogen/viral complex", "definition": "Complexes functioning at a host-pathogen or host-virus interface (viral terminase complex, PTEX complex, EDS1 complex, retroviral intasome)."},
    ("PCC", "Unresolved", "Miscellaneous"): {"count": 6, "examples": "intracellular protein-containing complex, catalytic complex", "definition": "Deliberately small catch-all for complexes too generic or too close to the ontology root to fit any functional bucket."},
    ("PCC", "Unresolved", "ChaperoneComplex"): {"count": 3, "examples": "Protein-folding chaperone complex", "definition": "Molecular-chaperone protein-folding complexes."},
}

def main():
    out = {
        "_meta": {
            "source": "README.md (GO_location_hierarchy project), lines ~381-943",
            "purpose": (
                "Structured branch/level4/level5 bucket definitions for the "
                "protein-dendrogram pipeline's Explanation Layer (Layer 4) prompt. "
                "Keys match location_primary_assignment.csv's native_branch, "
                "level4_key, level5_key columns exactly."
            ),
        },
        "branches": BRANCHES,
        "level4": {f"{b}::{k}": v for (b, k), v in LEVEL4.items()},
        "level5": {f"{b}::{l4}::{l5}": v for (b, l4, l5), v in LEVEL5.items()},
    }
    with open("/home/user/workspace/go_pipeline/bucket_definitions.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote bucket_definitions.json")
    print("branches:", len(out["branches"]))
    print("level4 buckets:", len(out["level4"]))
    print("level5 sub-buckets:", len(out["level5"]))

if __name__ == "__main__":
    main()
