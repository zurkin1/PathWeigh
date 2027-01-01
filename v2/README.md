# PathWeigh II – Graph-Based Belief Propagation for Pathway Activity Analysis

<img src="./data/pathway.svg" width="100%" alt="How PathWeigh II scores a pathway: interactions scaled by input-output agreement, averaged per component, then across components">

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-2025.11.22.689915-blue)](https://www.biorxiv.org/content/10.1101/2025.11.22.689915v1)

## Overview

PathWeigh II is an enhanced version of [PathWeigh](https://github.com/zurkin1/PathWeigh), introducing **graph-based network inference** for pathway activity calculation. While PathWeigh uses simple averaging of interaction activities, PathWeigh II employs **NetworkX-based graph decomposition** and **Gaussian-scaled belief propagation** to properly handle pathway topology.

PathWeigh II includes 311 curated pathways from KEGG and BioCarta. View the [full pathway list](https://github.com/zurkin1/PathWeigh/blob/master/v2/data/pathway_relations.csv).

## Key Improvements Over PathWeigh

1. **NetworkX Foundation**: Pathways represented as directed graphs of interactions, enabling efficient graph algorithms
2. **Component Decomposition**: Weakly connected components analyzed independently for principled handling of disconnected subnetworks
3. **Gaussian Scaling**: Interaction activity penalizes input-output belief inconsistency
4. **Simplified Codebase**: ~40% reduction in code complexity with improved readability and maintainability
5. **Parallel Processing**: Gene fitting and pathway scoring both run in parallel, taking about 2-5 minutes for 100 samples on an 8-core CPU
6. **Better Clustering**: 0.635 accuracy on the TCGA colorectal cancer dataset (577 samples, grouped by MSI status), compared with 0.433 for PathWeigh and 0.443 for GSEA

- Note: Currently supports RNA-seq data only (negative binomial distribution). Microarray support will be added in future releases.

## Algorithm

1. **UDP Calculation**: probability of being in "Up" state
For each gene across samples, fit a probability distribution to expression data assuming negative binomial distribution (RNA-seq)
2. **Pathway Activity**: Use pathway topology as NetworkX directed [graph](https://github.com/zurkin1/TIS/tree/main/data/graphs) (`DiGraph`)
3. **Belief Propagation**: Each interaction is scored by the UDP of its source genes, Gaussian-scaled down when the target genes disagree. Inhibitory interactions count as negative. Scores are averaged within each connected component of the pathway, and then across components.

## Installation

```bash
git clone https://github.com/zurkin1/PathWeigh.git
cd PathWeigh/v2
pip install -r requirements.txt
```

## Usage

See [sample_run.ipynb](sample_run.ipynb) for a full example: loading the data, calculating pathway activity, changing settings and adding your own pathways.

## Citation

If you use PathWeigh II in your research, please cite:

```bibtex
@article{livne2025pathweigh2,
  title={PathWeigh II: Graph-Based Belief Propagation for Pathway Activity Analysis},
  author={Livne, Dani},
  journal={bioRxiv},
  year={2025},
  doi={10.1101/2025.11.22.689915}
}
```

## License

Released under MIT License. See [LICENCE](../LICENCE) file.

## Contact

**Dani Livne**  
📧 dani.livne@yahoo.com  
GitHub: [@zurkin1](https://github.com/zurkin1)
