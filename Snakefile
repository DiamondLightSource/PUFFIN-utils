configfile: "~/Downloads/projects/data/xchem_pandda_test2/sample_subset.json"
configfile: "config.json"

rule all:
    input:
        expand("~/Downloads/projects/data/xchem_pandda_test2/processed_datasets/{dtag}/thumbnails/.complete", dtag = config["samples"])

rule generate_thumbnails:
    input:
        pandda_path= config["pandda_path"]
    output:
        output_dir = directory("{pandda_path}/processed_datasets/{dtag}/thumbnails"),
        complete = "{pandda_path}/processed_datasets/{dtag}/thumbnails/.complete"
    conda:
        config["conda_envs"]["thumbnails"]
    shell:
        """python src/generate_thumbnails.py --pandda_path {input.pandda_path} --dtag {wildcards.dtag}
         touch {output.complete}"""
            