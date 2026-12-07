rule copy_database:
  input:
  	database = database
  output:
    fasta = f"{database_prefix}.fasta"
  message:
  	f"Copying {database_name} to job-local reference folder"
  shell:
    """
    cp {input.database:q} {output.fasta:q}
    """


rule generate_kma_index:
  input:
    fasta = rules.copy_database.output.fasta
  params:
    prefix = database_prefix
  output:
  	name = f"{database_prefix}.name"
  conda:
    "../envs/serovar_dependencies.yaml"
  message:
  	f"Creating KMA index for {database_name}"
  shell:
  	"""
  	kma index -i {input.fasta:q} -o {params.prefix:q}
  	"""