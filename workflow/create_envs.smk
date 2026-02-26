"""
Helper Snakefile used exclusively by setup_envs.sh to pre-create all conda
environments on the login node. It bypasses the checkpoint in the main
workflow that prevents liftover.yaml from appearing in the static DAG.
Do not use this file to run the actual pipeline.
"""

rule all:
    input:
        "tmp_env_setup/variant_calling.done",
        "tmp_env_setup/liftover.done"

rule create_variant_calling_env:
    output:
        touch("tmp_env_setup/variant_calling.done")
    conda:
        "envs/variant_calling.yaml"
    shell:
        "echo 'variant_calling env ready'"

rule create_liftover_env:
    output:
        touch("tmp_env_setup/liftover.done")
    conda:
        "envs/liftover.yaml"
    shell:
        "echo 'liftover env ready'"
