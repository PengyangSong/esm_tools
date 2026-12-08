Wet/dry partition inputs

Coupled runs use the FESOM runtime namelist selected by the runscript YAML
(config_sources.config, normally namelist_dir/namelist.config), with the
resolved namelist_changes applied by ESM-Tools. env_fesom.py writes a private
runtime_namelist.config and exports WETDRY_PARTITION_NAMELIST and
WETDRY_FESOM_NPROC. Only MeshPath is replaced for the new submesh.

The legacy namelist.config in this directory is no longer read by the
coupling. gen_mesh_cst.R is still used.

Set the partition hierarchy in each runscript, for example:

fesom:
    nproc: 288
    add_namelist_changes:
        namelist.config:
            machine:
                n_levels: 2
                n_part: [9, 32]

For 512 ranks use [16, 32]. The effective hierarchy must multiply to nproc;
otherwise preparation fails before generating or publishing a mesh.

Standalone mesh-generation drivers supply their explicitly selected mesh
workflow namelist using the same two environment variables.
