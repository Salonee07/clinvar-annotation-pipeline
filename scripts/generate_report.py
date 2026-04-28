#!/usr/bin/env python3
import pandas as pd
import argparse
import sys

def generate_html_report(csv_file, output_file):
    df = pd.read_csv(csv_file)

    html = f"""<!DOCTYPE html>
<html>
<head>
    <title>ACMG Variant Classification Report</title>
    <style>
        body {{ font-family: Arial, sans-serif; margin: 40px; }}
        h1 {{ color: #2c3e50; }}
        h2 {{ color: #34495e; border-bottom: 2px solid #3498db; padding-bottom: 10px; }}
        table {{ border-collapse: collapse; width: 100%; margin-bottom: 30px; }}
        th, td {{ border: 1px solid #ddd; padding: 10px; text-align: left; }}
        th {{ background-color: #3498db; color: white; }}
        tr:nth-child(even) {{ background-color: #f9f9f9; }}
        .pathogenic {{ color: #e74c3c; font-weight: bold; }}
        .likely-pathogenic {{ color: #c0392b; font-weight: bold; }}
        .uncertain {{ color: #f39c12; }}
        .benign {{ color: #27ae60; }}
        .clinical-section {{ background-color: #f8f9fa; padding: 20px; margin: 20px 0; border-radius: 8px; }}
        .gene-info {{ display: grid; grid-template-columns: 1fr 1fr; gap: 15px; }}
        .info-label {{ font-weight: bold; color: #2c3e50; }}
        .criteria {{ font-size: 0.9em; color: #555; }}
    </style>
</head>
<body>
    <h1>ACMG Variant Classification Report</h1>
    <p>Total variants: {len(df)}</p>
"""

    for _, row in df.iterrows():
        gene = row.get('Gene', '')
        cls = row.get('Classification', row.get('ClinVar', ''))
        css_class = 'pathogenic' if 'pathogenic' in str(cls).lower() and 'likely' not in str(cls).lower() else 'likely-pathogenic' if 'likely pathogenic' in str(cls).lower() else 'uncertain'

        html += f"""
    <div class="clinical-section">
        <h2>{gene} - <span class="{css_class}">{cls.upper() if cls else 'UNKNOWN'}</span></h2>
        <table>
            <tr>
                <th>Chrom</th>
                <th>Position</th>
                <th>Ref</th>
                <th>Alt</th>
                <th>CADD</th>
                <th>gnomAD</th>
            </tr>
            <tr>
                <td>{row.get('CHROM', '')}</td>
                <td>{row.get('POS', '')}</td>
                <td>{row.get('REF', '')}</td>
                <td>{row.get('ALT', '')}</td>
                <td>{row.get('CADD', '')}</td>
                <td>{row.get('gnomAD', '')}</td>
            </tr>
        </table>

        <h3>Gene Function</h3>
        <p>{row.get('Gene_Function', 'Unknown')}</p>

        <h3>Associated Diseases</h3>
        <p>{row.get('Associated_Diseases', 'No established clinical information')}</p>

        <h3>Drug Response</h3>
        <p>{row.get('Drug_Response', 'No established targeted therapy')}</p>

        <h3>ACMG Criteria</h3>
        <p class="criteria">{row.get('ACMG_Criteria_Explanation', 'No criteria assigned')}</p>

        <h3>Clinical Interpretation</h3>
        <p><strong>{row.get('Clinical_Interpretation', 'Clinical significance undetermined')}</strong></p>
    </div>
"""

    html += """</body>
</html>"""

    with open(output_file, 'w') as f:
        f.write(html)

def main():
    parser = argparse.ArgumentParser(description='Generate HTML report')
    parser.add_argument('input', help='Filtered variants CSV')
    parser.add_argument('output', help='Output HTML file')
    args = parser.parse_args()
    generate_html_report(args.input, args.output)

if __name__ == '__main__':
    main()
