import os
import json

def create_json_sarek(mosaic_dir, args, TEMPLATE_JSON_SAREK, out_csv, error_and_exit):
    """
    Create the Sarek JSON file from the template and populate it based on arguments and CSV path.
    """
    print("\n=== Creating JSON ===")
    out_json = os.path.join(mosaic_dir, f"{args.run_id}_sarek_inputs.json")
    with open(TEMPLATE_JSON_SAREK) as jf:
        data = json.load(jf)
    data['input'] = os.path.abspath(out_csv)
    data['outdir'] = os.path.abspath(mosaic_dir)

    if args.caller:
        data['tools'] = args.caller
        print(f"✔ Variant callers defined: {args.caller}")

    if args.bam_dir:
        data['step'] = "variant_calling"
        print(f"✔ Sarek's step defined: variant_calling")
    if args.hg38:
        data['genome'] = "GATK.GRCh38"
        data['dbsnp'] = "/bioinfo/refData/annotations/dbSNP/151_hg38/All_20180418.vcf.gz"
        data['dbsnp_tbi'] = "/bioinfo/refData/annotations/dbSNP/151_hg38/All_20180418.vcf.gz.tbi"
        data['known_indels'] = "/bioinfo/refData/iGenomes/Homo_sapiens/GATK/GRCh38/Annotation/GATKBundle/beta/Homo_sapiens_assembly38.known_indels.vcf.gz"
        data['known_indels_tbi'] = "/bioinfo/refData/iGenomes/Homo_sapiens/GATK/GRCh38/Annotation/GATKBundle/beta/Homo_sapiens_assembly38.known_indels.vcf.gz.tbi"
        data['fasta'] = "/mnt/chu-ngs/refData/genome/hg38/hg38.fa"
        data['fasta_fai'] = "/mnt/chu-ngs/refData/genome/hg38/hg38.fa.fai"
        data['intervals'] = "/bioinfo/refData/intervals/bedFiles/Twist_ctDNA_v2-hg38_1.bed"
        print("HG38 option activated : pathways modified for hg38 analysis")

    if args.bed:
        if not os.path.isfile(args.bed):
            error_and_exit(f"Provided BED file not found : {args.bed}")
        data['intervals'] = os.path.abspath(args.bed)
        print(f"✔ Custom BED file used for intervals : {args.bed}")

    if args.genomeref:
        if not os.path.isfile(args.genomeref):
            error_and_exit(f"Provided fasta genome file not found : {args.genomeref}")
        data['fasta'] = os.path.abspath(args.genomeref)
        data['fasta_fai'] = data['fasta'] + '.fai'
        if not os.path.isfile(data['fasta_fai']):
            error_and_exit(f"Fasta genome index (.fai) file not found : {data['fasta_fai']}")
        print(f"✔ FASTA genome file and index found:\n  - {data['fasta']}\n  - {data['fasta_fai']}")

    with open(out_json, 'w') as jf:
        json.dump(data, jf, indent=2)
    print(f"✔ Generated JSON: {out_json}")
    return out_json