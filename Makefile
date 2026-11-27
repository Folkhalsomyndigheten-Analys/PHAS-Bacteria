clean:
	rm -rf work/
	rm -rf .nextflow.log*
	rm -rf results/*
ion:
	nextflow run main.nf -resume -profile test --platform ion --input data/metadata_ion.csv
illumina:
	nextflow run main.nf -resume -profile test --platform illumina --input data/metadata_illumina.csv
nanopore:
	nextflow run main.nf -resume -profile test --platform nanopore --input data/metadata_nanopore.csv

