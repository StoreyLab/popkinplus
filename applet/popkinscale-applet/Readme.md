<!-- dx-header -->
# popkin+ applet 

A specialized container applet designed to port and execute the `popkin+` software on the DNAnexus Platform.
This wrapper facilitates scalable kinship analysis for large-scale genomic datasets for UKBB data. 
For more information about applet, see <https://documentation.dnanexus.com/>.

## How to build 

First follow the instructions in <https://documentation.dnanexus.com/downloads> to install DNAnexus Platform SDK. Then build the applet using `dx build`. 

```
cd applet/popkinscale-applet
dx build 
```

## How to run 

Assuming the PLINK-formatted genotype data is stored in the Results/genotype/ directory (with the prefix tmp), and the target directory for the kinship output is Results/kinship/. To compute the kinship matrix using the popkin+ applet, execute the following command:

```
project_id="XXXXXXXXX" # replace with your UKBB-RAP project ID
infile=${project_id}:Results/genotype/tmp"
outdir=${project_id}:Results/kinship"
outfile="tmp"

cmd="popkin+ --bfile ${infile} --out ${outfile}"
dx run popkinscale-applet \
    -icmd="${cmd}" \
    --destination "${outdir}" \
    --brief \
    --yes \
    --priority high
```
