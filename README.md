# PTree
Replication package for the paper "Growing the Efficient Frontier on Panel Trees" accepted to the Journal of Financial Economics.

# How to install **PTree**

- assume Mac/Linux user
- use command line, go to folder where you store github repos
- git clone this repo to your machine
- run `ls` command, you should see **PTree** printed
- run `R CMD INSTALL PTree -c`

For windows users, install the package in R session:
*install.packages("your_directory/PTree", repos = NULL, type = "source")*

# Repository layout

- `analysis/scripts/`: A-share analysis scripts maintained for this project. Start with `rolling_train.R` for fixed-parameter walk-forward training or `rolling_tune.R` for validation-set hyperparameter selection.
- `data/`: local A-share datasets and data-preparation notes. Large CSV, RDS, and Parquet files are excluded from Git.
- `output/`: logs, fitted models, and analysis results.
- `R/` and `src/`: the PTree R package interface and C++ implementation. Keep these at the repository root because R package build tools expect this layout.
- `replication-JFE/`: the original paper replication project, including its own data, experiments, and exhibit-generation script.

The analysis scripts use `E:/PTree/data` and `E:/PTree/output` paths. Run them with the repository at `E:/PTree`.

# How to start using **PTree** and Replicate the results

- in command line: `cd ./replication-JFE/`
- in command line: `sh ProduceExhibits.sh`

# Reference

- Welcome to cite our paper for PTrees.
- Open Access paper on JFE website: [Growing the Efficient Frontier on Panel Trees](https://doi.org/10.1016/j.jfineco.2025.104024)


@article{cong2025ptree,
    title={Growing the efficient frontier on panel trees},
    ​author={Cong, Lin William and Feng, Guanhao and He, Jingyu and He, Xin},
    ​journal={Journal of Financial Economics, forthcoming},
    ​year={2025},
    Volume={167}
​}



# Contact 

Xin He 

Email: xin.he@ustc.edu.cn 

Homepage: www.xinhesean.com 
