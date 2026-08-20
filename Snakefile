configfile: "xchem_pandda_test2/subset_samples.json"

rule all:
    input:
        expand("xchem_pandda_test2/processed_datasets/{dtag}/thumbnails/.complete", dtag = config["samples"])

rule generate_thumbnails:
    input:
        pandda_path="xchem_pandda_test2"
    output:
        output_dir = directory("{pandda_path}/processed_datasets/{dtag}/thumbnails"),
        complete = "{pandda_path}/processed_datasets/{dtag}/thumbnails/.complete"
    conda:
        "/Users/erin/micromamba/envs/thumbnails"
    shell:
        """python generate_thumbnails.py --pandda_path {input.pandda_path} --dtag {wildcards.dtag}
         touch {output.complete}"""
            