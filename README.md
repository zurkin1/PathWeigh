# PathWeigh - Quantifying the Behavior of Pathway Cascades

<img src="src/data/pathway.svg" width="100%" alt="How PathWeigh scores a pathway: gene probabilities, interaction activities and the average pathway activity">

## Overview
PathWeigh is a Python tool that measures pathway activity from RNA-seq data. It treats each pathway as a graph and uses your gene expression values to score how active it is in each sample. It comes with 581 curated pathways, and you can add your own.

**Note:** a newer version is available, see [PathWeigh II](v2/README.md).

## Installation
Clone the repository and install the requirements:

```
git clone https://github.com/zurkin1/PathWeigh.git
cd PathWeigh
pip install -r requirements.txt
```

## Input Data
1. `input.csv`: A gene expression matrix representing cell populations, with dimensions `(n_genes) x (k_cells)`.
2. Gene symbols are provided in the first column (in the [HUGO standard](https://www.genenames.org/)).
3. Expression data accepts standard RNA-seq normalization methods, e.g. TPM, RPKM, or FPKM.

## Quick Start
See [rnaseq.ipynb](src/rnaseq.ipynb) for a full example, from the input file to pathway activity scores.

## Supported Pathways
PathWeigh currently supports 581 curated pathways. Click the following link to view the full list: [supported pathways.](src/data/pathnames.txt) To add your own, follow the [guide for adding a new pathway](src/data/guide.md).

## License
PathWeigh is available under the MIT license. See the [LICENCE](LICENCE) file for more details.

## Support
For questions, issues, or feature requests, please open an issue on our GitHub repository. Pull requests are welcome.
For additional support, contact: zurkin at yahoo dot com.

## Citation
If you use PathWeigh in your research, please cite our paper:

Livne, D., Efroni, S. (2022). PathWeigh – Quantifying the Behavior of Biochemical Pathway Cascades. In: Rojas, I., Valenzuela, O., Rojas, F., Herrera, L.J., Ortuño, F. (eds) Bioinformatics and Biomedical Engineering. IWBBIO 2022. Lecture Notes in Computer Science(), vol 13347. Springer, Cham. https://doi.org/10.1007/978-3-031-07802-6_29

## Acknowledgments
We thank the reviewers of this work for their valuable feedback and contributions.
