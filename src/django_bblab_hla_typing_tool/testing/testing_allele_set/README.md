# Allele set for testing

This directory contains CSV files that are used to generate the "testing set" of
HLA standards.  We use the `reformat_old_alleles` script in the HLA algorithm
package to process the manually-created CSV files into a YAML file that the HLA
algorithm can use (we don't directly generate the YAML file as there's a
checksum that must be computed in the YAML).
