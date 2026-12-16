# Main figures

The scripts redraw selected reported values, and the historical MTAG plotting helper can use the original full trait output when available. They do not by themselves refit statistical models, regenerate missing panels or guarantee pixel-identical figures. Figure-specific source mappings and unresolved original script versions are in `09_Documentation/main_artifact_mapping.csv`.

The original images and candidate reference PDFs are copied into the ignored `Local_reference/` folder on the author’s workstation, with source paths and hashes in `09_Documentation/reference_file_manifest.csv`. Copying them preserves the originals; these local reference assets are not included in the public GitHub checkout.

`39_original_mtag_plot_adapted.R` retains the original Figure 5a–c plotting operations and settings from archived script `011_fig5_mtag_plot.R`. Its adaptations remove package installation and workspace clearing, replace the obsolete X: path with configured input paths, avoid overwriting outputs and omit the combined figure if any original trait file is absent. The available original depression file ran successfully; the output is not byte-identical to the saved historical PNG.
