import pandas as pd
import numpy as np

# Load data (change separator if needed)
df = pd.read_csv("allspecies.final_blast_summary.exon2_exon3_combined.csv", sep="\t") 

# Sort by CONTIG then START
df = df.sort_values(by=["CONTIG", "START"]).reset_index(drop=True)

# Previous row values
df["CONTIG_prev"] = df["CONTIG"].shift(1)
df["START_prev"] = df["START"].shift(1)
df["STOP_prev"] = df["STOP"].shift(1)

# Posterior row values
df["CONTIG_post"] = df["CONTIG"].shift(-1)
df["START_post"] = df["START"].shift(-1)
df["STOP_post"] = df["STOP"].shift(-1)

# a) DIST_1
df["DIST_1"] = np.where(
    df["CONTIG_post"] == df["CONTIG"],
    df["START_post"] - df["STOP"],
    "NA"
)

# b) DIST_2
df["DIST_2"] = np.where(
    df["CONTIG"] == df["CONTIG_prev"],
    df["START"] - df["STOP_prev"],
    "NA"
)

# c) MIN_DIST
df["MIN_DIST"] = df[["DIST_1", "DIST_2"]].apply(
    lambda x: min([float(v) for v in x if v != "NA"], default="NA"),
    axis=1
)


# Drop helper columns if you want
df = df.drop(columns=[
    "CONTIG_prev", "START_prev", "STOP_prev",
    "CONTIG_post", "START_post", "STOP_post"
])

#################### Add hit_ID column - first, create PRE/POST dist; then, if they're equal to current, create column that pastes the two hit "ID" names

df["MIN_DIST_PRE"] = df["MIN_DIST"].shift(1)
df["MIN_DIST_POST"] = df["MIN_DIST"].shift(-1)

df["ID_PRE"] = df["ID"].shift(1)
df["ID_POST"] = df["ID"].shift(-1)                          # Create ID pre and post for pasting names

df["BOTH_HITS_PRE"] = np.where(
    df["MIN_DIST"] == df["MIN_DIST_PRE"],
    df["ID_PRE"]+"_"+df["ID"],
    "NA"
)                                                           # This pastes both IDs in case the match is with the previous. Now same with post, but notice the inverse order when pasting!

df["BOTH_HITS_POST"] = np.where(
    df["MIN_DIST"] == df["MIN_DIST_POST"],
    df["ID"]+"_"+df["ID_POST"],
    "NA"
)

# An now simply keep the cell that has the name (or otherwise write NA) - that's exactly what the next line of code does, keeps the first if it isn't NA, otherwise keeps the second

df[["BOTH_HITS_PRE", "BOTH_HITS_POST"]] = (
    df[["BOTH_HITS_PRE", "BOTH_HITS_POST"]].replace("NA", pd.NA)
)                                                                                           # Had to replace "NA" with real NAs couse it wasn't working

df["BOTH_HITS"] = df["BOTH_HITS_PRE"].combine_first(df["BOTH_HITS_POST"])

# Drop the helper columns

df = df.drop(columns=[
    "ID_PRE", "MIN_DIST_PRE", "BOTH_HITS_PRE", "DIST_2","DIST_1",
    "ID_POST", "MIN_DIST_POST", "BOTH_HITS_POST"
])

# Apply the following hard filter (checked empirically) - if nearest distance is below 2615 bp, then don't consider them the same exon

df["MIN_DIST"] = pd.to_numeric(df["MIN_DIST"], errors="coerce")                         # Have to change min_dist to numeric

df["BOTH_HITS"] = np.where(
    df["MIN_DIST"] > 2615,
    df["ID"],
    df["BOTH_HITS"]
)

# IMPORTANT! For cases where both of these result in NA, write df["ID"] as BOTH HITS to avoid confusion between themselves!

df["BOTH_HITS"] = np.where(
    df["BOTH_HITS"].isna(),
    df["ID"],
    df["BOTH_HITS"]
)

# Save result
df.to_csv("allspecies.final_blast_summary.exon2_exon3_combined.def.csv", index=False, sep="\t")
