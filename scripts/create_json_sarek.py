import os
import json

def create_json_sarek(mosaic_dir, args, TEMPLATE_JSON_SAREK,TEMPLATE_JSON_SAREK_HG38, out_csv, error_and_exit):
    """
    Create the Sarek JSON file from the template and populate it based on arguments and CSV path.
    """
    print("\n=== Creating JSON ===")
    out_json = os.path.join(mosaic_dir, f"{args.run_id}_sarek_inputs.json")
    if not args.hg38:
        with open(TEMPLATE_JSON_SAREK) as jf:
            data = json.load(jf)
    else:
        with open(TEMPLATE_JSON_SAREK_HG38) as jf:
            data = json.load(jf)
    data['input'] = os.path.abspath(out_csv)
    data['outdir'] = os.path.abspath(mosaic_dir)

    if args.umi:
        data['umi_read_structure'] = "5M2S+T 5M2S+T"
        print(" ^|^t Added umi_read_structure: 5M2S+T 5M2S+T")

    if args.caller:
        data['tools'] = args.caller
        print(f"✔ Variant callers defined: {args.caller}")

    if args.bam_dir:
        data['step'] = "variant_calling"
        print(f"✔ Sarek's step defined: variant_calling")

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
