import os
import glob
import pandas as pd

configfile: "config.yaml"



# --- Python File Discovery ---
RAW_DIR = config["paths"]["raw_data_dir"]
RAW_FILES = glob.glob(os.path.join(RAW_DIR, "**/*.gz"), recursive=True)

# Helper to get ID from filename and remove '_analysis' suffix
def get_id(path):
    # Get the filename without extension (e.g., "Sample_analysis.txt")
    filename = os.path.basename(path).split('.')[0]
    
    # Replace the specific suffix with an empty string
    return filename.replace('_analysis', '')

# Dictionary mapping Sample_ID -> FilePath
SAMPLE_MAP = {get_id(f): f for f in RAW_FILES}
SAMPLES = list(SAMPLE_MAP.keys())
COVERAGES = [str(c) + "X" for c in config["params"]["coverages"]]
MODS = config["params"]["mods"]
LAMBDA_SEL = config["elastic_net"]["lambdas"]


rule all:
    input:
        # 1. Manifest
        os.path.join(config["paths"]["data_dir"], "manifest.csv"),
        
        # Final Data Output 
        expand(os.path.join(config["paths"]["data_dir"], f"beta_matrix_{COV}_{{mod}}.rds"), mod=MODS),
        
        # Plots (CpG detection)
        os.path.join(config["paths"]["res_dir"], f"CpG_detection_threshold_{COV}.png"),

        expand(
            "res/plots/clock_{cov}_{mod}_{lambda_sel}.png",
            cov=COV,
            mod=MODS,
            lambda_sel=LAMBDA_SEL
        ),
        expand("res/stats/clock_grpnet_{cov}.csv", cov=COV),
        expand("res/stats/clock_grpnet_5mChflux_{cov}.csv", cov=COV)

# --- Generate Manifest ---
# Initial scan of the data directory.
# This bridges the gap between Snakemake discovery and R scripts
rule gen_manifest:
    output:
        os.path.join(config["paths"]["data_dir"], "manifest.csv")
    run:
        # 1. Create the DataFrame from your global SAMPLE_MAP dictionary
        # list(SAMPLE_MAP.items()) creates a list of tuples: [('ID1', 'path1'), ('ID2', 'path2')]
        df = pd.DataFrame(list(SAMPLE_MAP.items()), columns=['Sample_ID', 'File_Path'])
        
        # 2. Now df exists, so you can save it
        df.to_csv(output[0], index=False)

# --- 3. Submodule ---

module loci_selection:
    snakefile: "02_select_loci/Snakefile"
    config: config

use rule * from loci_selection


module loocv:
    snakefile: "03_elastic_net/Snakefile"
    config: config

use rule * from loocv


