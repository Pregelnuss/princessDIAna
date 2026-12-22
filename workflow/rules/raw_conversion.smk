# Only needed for .raw files, .d is used as is.

rule thermoraw:
	input:
		raw = os.path.join(config["data_dir"], "{sample}.raw")
	output:
		mzml = os.path.join(config["results_dir"], "mzml/{sample}.mzML")
	log:
		"logs/thermoraw/{sample}.log"
	conda:
		"../envs/thermoraw.yaml"
	threads: 8
	shell:
		"ThermoRawFileParser -i {input.raw} -b {output.mzml} -f=2 2> {log}"
