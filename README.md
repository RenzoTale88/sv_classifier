# sv_classifier
This is a toy codebase to classify explicit SVs in a VCF file like the ones from minigraph-cactus or PGGB. In simple words, it checks the alleles present at each variant in a given VCF and assess whether they are:
1. An insertion (INS)
1. A deletion (DEL)
1. A duplication (DUP)
1. An inversion (INV)
1. An inverted duplication (IDP)
1. A more complex event (CPX)

The software is... crude. It is mostly a convenience utility I put together in the attempt to facilitate the interpretation of the outputs from pangenome tool such as minigraph-cactus.
The input should contain the length metrics computed by [vcflength](https://github.com/vcflib/vcflib/blob/master/doc/vcflength.md) from [vcflib](https://github.com/vcflib/vcflib). 

**Therefore: use caution in interpret the results**

## How does it classify the variants:
The tool uses a simple euristic. If the variant is longer than the desired size L (50bp by default), then check:
1. If ref>Lbp and alt == 1: treat as a deletion
1. If ref==1 and the length is >L:
    1. If the levenshtein distance between the L nucleotides preceding the start size of the allele is >95%, then classify as DUP
    1. If the levenshtein distance between the L nucleotides preceding the start size of the reverse-complement of the allele is >95%, then classify as IDP
    1. If both are >95%, then it is palindromic, and treat as DUP
    1. Otherwise, treat as a simple insertion
1. Everything else is a complex event (CPX)

## Installation
You need rust to be installed, then clone and compile:
```
git clone https://www.github.com/RenzoTale88/sv_classifier
cd SVcf_Typer
cargo install --path .
```