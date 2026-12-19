from os import path
PPI_NETWORKS_PATTERN = "|".join(config["ppi_networks"])


############################
#   PRE-MODULE DETECTION   #
############################

rule strip_string_species_id:
    input:
        path.join(config["network_dir"], "ppi_raw/{network}.txt")
    output:
        path.join(config["network_dir"], "{network}.txt")
    wildcard_constraints:
        network = PPI_NETWORKS_PATTERN
    shell:
        "python scripts/ppi_util/strip_string_species_id.py "\
        "{input} {output}"

rule filter_network_to_threshold:
    input:
        path.join(config["network_dir"], "ppi_raw/{network}.txt")
    output:
        path.join(config["network_dir"], "ppi_raw/{network}-{threshold}.txt")
    wildcard_constraints:
        network = PPI_NETWORKS_PATTERN
    shell:
        "python scripts/ppi_util/filter_network_to_threshold.py "\
        "{input} {wildcards.threshold} {output}"

rule prepare_uniprot_to_gene:
    input:
        "{0}/Nb/Nb_gene_descriptions.csv".format(config["gene_desc_dir"])
    output:
        "{0}/msu_mapping/uniprot_to_msu.pickle".format(config["gene_id_mapping_dir"])
    shell:
        "python scripts/ppi_util/prepare_uniprot_to_gene.py " \
        "{{input}} {0}/msu_mapping uniprot_to_msu".format(config["gene_id_mapping_dir"])

rule get_proteins_from_network:
    input:
        path.join(config["network_dir"], "{network}.txt")
    output:
        "{0}/all_proteins/{{network}}/uniprot/all-proteins.txt".format(config["ppi_dir"])
    wildcard_constraints:
        network = PPI_NETWORKS_PATTERN
    shell:
        "python scripts/network_util/get-nodes-from-network.py " \
        "{{input}} {0}/all_proteins/{{wildcards.network}}/uniprot " \
        "--name all-proteins".format(config["ppi_dir"])

rule convert_all_proteins_to_genes: #
    input:
        proteins_file="{0}/all_proteins/{{network}}/uniprot/all-proteins.txt".format(config["ppi_dir"]),
        protein_to_gene_mapping="{0}/msu_mapping/uniprot_to_msu.pickle".format(config["gene_id_mapping_dir"])
    output:
        "{0}/all_genes/{{network}}/MSU/all-genes.txt".format(config["raw_enrich_dir"])
    wildcard_constraints:
        network = PPI_NETWORKS_PATTERN
    shell:
        "python scripts/ppi_util/convert_all_prot_to_gene.py " \
        "{{input.proteins_file}} {{input.protein_to_gene_mapping}} " \
        "{0}/all_genes/{{wildcards.network}}/MSU".format(config["raw_enrich_dir"])

###############################
#   PRE-ENRICHMENT ANALYSIS   #
###############################

# force snakemake to process uniprot
ruleorder: convert_modules_uniprot_to_msu > get_clusterone_modules
ruleorder: convert_modules_uniprot_to_msu > restore_node_labels_from_int_to_id

rule convert_modules_uniprot_to_msu:
    input:
        module_file = "{0}/{{network}}/uniprot/{{algo}}/{{param}}/{{algo}}-module-list.tsv".format(config["network_mod_dir"]),
        mapping_file="{0}/msu_mapping/uniprot_to_msu.pickle".format(config["gene_id_mapping_dir"])
    output:
        "{0}/{{network}}/MSU/{{algo}}/{{param}}/{{algo}}-module-list.tsv".format(config["network_mod_dir"])
    wildcard_constraints:
        network = PPI_NETWORKS_PATTERN
    shell:
        "python scripts/ppi_util/convert_mod_prot_to_gene.py " \
        "{{input.module_file}} {{input.mapping_file}} " \
        "{0}/{{wildcards.network}}/MSU/{{wildcards.algo}}/{{wildcards.param}} ".format(config["network_mod_dir"])
