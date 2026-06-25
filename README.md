# sv_classifier
This is a toy codebase to classify explicit SVs in a VCF file like the ones from minigraph-cactus or PGGB. In simple words, it checks the alleles present at each variant in a given VCF and assess whether they are:
1. An insertion (INS)
1. A deletion (DEL)
1. A duplication (DUP)
1. An inversion (INV)
1. An inverted duplication (IDP)
1. A more complex event (CPX)

The software is... crude. It is mostly a convenience utility I put together in the attempt to facilitate the interpretation of the outputs from pangenome tool such as minigraph-cactus, as well as to play with rust, and is yet ot be optimized (so, sorry if it is a bit slow).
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
If the length of the allele is less than L, then it will not be classified (NAN)

## Installation
You need rust to be installed, then clone and compile:
```
git clone https://www.github.com/RenzoTale88/sv_classifier
cd SVcf_Typer
cargo install --path .
```

## Usage
To use the tool, first annotate your VCF with vcflength:
```
vcflength my.vcf.gz | bgzip -c > my.len.vcf.gz
tabix -p my.len.vcf.gz
```

Then you can run the tool on it:
```
sv_classifier \
    -i my.len.vcf.gz \
    -o my.len.classif.vcf.gz \
    -l 50 \
    -f reference.fna \
    -O z
```

This will save a bgzipped VCF file with INFO/SVTYPE added. You can change the type of output following the same convention as bcftools (`v`=VCF, `z`=VCF.GZ, `u`=uncompressed BCF, `b`=BCF).

