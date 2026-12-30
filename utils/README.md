# Bundled third-party code

Code in this folder was written by other people and is redistributed here so
that the templates run from this folder alone, with no additional downloads
and nothing to put on the MATLAB path by hand. Each subfolder keeps its
original licence text.

The templates add this folder to the MATLAB path themselves at the point
where they resolve their own location, so no setup step is required.

## cbrewer

ColorBrewer colour tables for MATLAB.

- Author: Charles Robert
- Source: MATLAB File Exchange, "cbrewer : colorbrewer schemes for Matlab"
- Licence: BSD 2-clause, in `cbrewer/LICENSE.txt`, which permits
  redistribution provided the copyright notice and licence are retained.
- The colour specifications themselves were developed by Cynthia Brewer
  (http://colorbrewer.org/), as the header of `cbrewer.m` records.

Files: `cbrewer.m`, `interpolate_cbrewer.m`, `plot_brewer_cmap.m` and the
colour table data in `colorbrewer.mat`. `plot_brewer_cmap.m` is only reached
when `cbrewer` is called with no arguments to preview the available tables.

Six templates use it, for the per-state colours and the landscape colormap:
`Effective_dimensionality_bootstrap_template.m`,
`HMM_neural_states_template.m`,
`Energy_landscape_Kramers_template.m`,
`LDA_distance_and_decoding_template.m`,
`Lifetime_sparseness_tuning_template.m` and
`Two_node_mutual_inhibition_model_template.m`.

## magma

The `magma` colormap from matplotlib, as a MATLAB function.

- Author of this MATLAB implementation: Stephen Cobeldick
- The colormap itself was designed by Nathaniel J. Smith and Stefan van der
  Walt and placed in the public domain (http://bids.github.io/colormap/).
- Licence: Apache 2.0, in `magma/LICENSE.txt`, which permits redistribution
  provided the licence travels with the code.

Files: `magma.m` and `labinterp.m`, which `magma.m` calls to interpolate the
256-entry table in Lab space. Both carry their licence notice in-file.

Used by `HMM_neural_states_template.m` for the emission matrix. A sequential,
perceptually uniform map matters there: the panel is read for which state each
unit prefers, and a map with bright or dark bands in the middle invents
boundaries the numbers do not have.

## Not bundled

`run_umap` is NOT here. It is a large toolbox with its own licence and
installation story, and only `UMAP_density_map_and_clusters_template.m`
needs it; that template's header says where to get it. The other templates
do not depend on it.
