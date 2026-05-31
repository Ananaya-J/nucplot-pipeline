#!/usr/bin/env python3
"""
parse_bonds.py
Parse NUCPLOT .bond files and export contacts to Excel.

Usage:
    python scripts/parse_bonds.py results/8EXA/8EXA.bond [results/9LIR/9LIR.bond ...]
    python scripts/parse_bonds.py results/*/  *.bond      # globs work too
    python scripts/parse_bonds.py --out contacts.xlsx results/8EXA/8EXA.bond ...
"""
import re
import sys
import argparse
from pathlib import Path

# ── optional Excel output ────────────────────────────────────────────────────
try:
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter
    EXCEL_OK = True
except ImportError:
    EXCEL_OK = False

# ── residue mappings ─────────────────────────────────────────────────────────
AA3 = {'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE','LEU','LYS',
       'MET','PHE','PRO','SER','THR','TRP','TYR','VAL','MSE','MG','ZN','MN','CA'}
RNA1 = {'A','U','G','C','I'}
DNA3 = {'DA','DT','DG','DC','DI'}
NUC_ALL = RNA1 | DNA3


# ── parser ───────────────────────────────────────────────────────────────────
def parse_bond_file(filepath: Path) -> dict:
    """
    Parse a NUCPLOT .bond file.
    Returns {'H-bond': [...], 'Non-bonded': [...]}
    Each contact is a dict with keys:
        prot_res, prot_chain, prot_resnum, prot_atom,
        nuc_res,  nuc_chain,  nuc_resnum,  nuc_atom,
        nuc_type, distance, contact_type
    """
    content = filepath.read_text()
    result = {'H-bond': [], 'Non-bonded': []}

    def _parse_line(line, contact_type):
        tok = line.strip().split()
        if len(tok) < 7:
            return None
        try:
            dist = float(tok[-1])
        except ValueError:
            return None

        if tok[0] in AA3:
            try:
                pr, pc, pn, pa = tok[0], tok[1], int(tok[2]), tok[3]
                nt = tok[4:]
            except (ValueError, IndexError):
                return None
        elif tok[0] in NUC_ALL:
            nt = tok[:4]
            rest = tok[4:]
            if not rest or rest[0] not in AA3:
                return None
            try:
                pr, pc, pn, pa = rest[0], rest[1], int(rest[2]), rest[3]
            except (ValueError, IndexError):
                return None
        else:
            return None

        if len(nt) < 4:
            return None
        nr, nc, na = nt[0], nt[1], nt[3]
        try:
            nn = int(nt[2])
        except ValueError:
            return None

        return {
            'prot_res':    pr,
            'prot_chain':  pc,
            'prot_resnum': pn,
            'prot_atom':   pa,
            'nuc_res':     nr,
            'nuc_chain':   nc,
            'nuc_resnum':  nn,
            'nuc_atom':    na,
            'nuc_type':    'RNA' if nr in RNA1 else 'DNA',
            'distance':    round(dist, 2),
            'contact_type': contact_type,
        }

    hb_sec = re.search(r'Hydrogen Bonds.*?\n(.*?)(?:\*\*\*\*|\Z)', content, re.DOTALL)
    nb_sec = re.search(r'Non Bonded.*?\n(.*?)(?:\*\*\*\*|\Z)',  content, re.DOTALL)

    skip_hb = {'Donor', 'Acceptor', '---'}
    skip_nb = {'protein', 'DNA', '---'}

    if hb_sec:
        for line in hb_sec.group(1).splitlines():
            if not line.strip() or any(s in line for s in skip_hb):
                continue
            c = _parse_line(line, 'H-bond')
            if c:
                result['H-bond'].append(c)

    if nb_sec:
        for line in nb_sec.group(1).splitlines():
            if not line.strip() or any(s in line for s in skip_nb):
                continue
            c = _parse_line(line, 'Non-bonded')
            if c:
                result['Non-bonded'].append(c)

    return result


def print_summary(pdb_id: str, contacts: dict):
    hb = contacts['H-bond']
    nb = contacts['Non-bonded']
    rna_hb = sum(1 for c in hb if c['nuc_type'] == 'RNA')
    dna_hb = sum(1 for c in hb if c['nuc_type'] == 'DNA')
    print(f"\n{'─'*55}")
    print(f"  {pdb_id}")
    print(f"  H-bonds:     {len(hb):>4}  (RNA: {rna_hb}, DNA: {dna_hb})")
    print(f"  Non-bonded:  {len(nb):>4}")
    print(f"  Total:       {len(hb)+len(nb):>4}")
    print(f"{'─'*55}")
    if hb:
        print(f"  Sample H-bonds:")
        for c in hb[:3]:
            print(f"    {c['prot_res']}{c['prot_resnum']} {c['prot_atom']}"
                  f"  →  {c['nuc_res']}{c['nuc_resnum']} {c['nuc_atom']}"
                  f"  [{c['nuc_type']}]  {c['distance']} Å")


# ── Excel writer ─────────────────────────────────────────────────────────────
def write_excel(all_results: dict, out_path: Path):
    if not EXCEL_OK:
        print("openpyxl not installed — skipping Excel output (pip install openpyxl)")
        return

    thin   = Side(style='thin', color='CCCCCC')
    BORDER = Border(left=thin, right=thin, top=thin, bottom=thin)

    def mf(size=9, bold=False, color=None, italic=False):
        kw = dict(name='Arial', size=size, bold=bold, italic=italic)
        if color:
            kw['color'] = color
        return Font(**kw)

    def mfill(rgb):
        return PatternFill('solid', start_color=rgb)

    def hdr(cell, fill_rgb, font_color='FFFFFF', size=10):
        cell.fill      = mfill(fill_rgb)
        cell.font      = mf(size=size, bold=True, color=font_color)
        cell.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
        cell.border    = BORDER

    def data_cell(cell, fill_rgb, bold=False, color=None, align='left'):
        cell.fill      = mfill(fill_rgb)
        cell.font      = mf(bold=bold, color=color)
        cell.alignment = Alignment(horizontal=align, vertical='center')
        cell.border    = BORDER

    COLS      = ['Contact Type','Protein Residue','Prot Chain','Prot Res #','Prot Atom',
                 'Nucleic Acid','Nuc Chain','Nuc Res #','Nuc Atom','Nuc Type','Distance (Å)']
    COL_WIDTHS = [14, 12, 11, 11, 11, 11, 11, 11, 11, 10, 13]

    wb = Workbook()

    # ── Summary sheet ───────────────────────────────────────────────────────
    ws_sum = wb.active
    ws_sum.title = 'Summary'
    ws_sum.sheet_view.showGridLines = False

    ws_sum['A1'] = 'NUCPLOT Contact Analysis'
    ws_sum['A1'].font = mf(size=14, bold=True, color='1F3864')
    ws_sum.merge_cells('A1:I1')
    ws_sum['A1'].alignment = Alignment(horizontal='center', vertical='center')
    ws_sum.row_dimensions[1].height = 28

    sum_hdrs = ['PDB ID','H-bonds','RNA H-bonds','DNA H-bonds','Non-bonded','Total']
    for col, h in enumerate(sum_hdrs, 1):
        hdr(ws_sum.cell(3, col, h), '1F3864')
    ws_sum.row_dimensions[3].height = 28

    for i, (pdb_id, contacts) in enumerate(all_results.items()):
        hb = contacts['H-bond']; nb = contacts['Non-bonded']
        rna_hb = sum(1 for c in hb if c['nuc_type'] == 'RNA')
        dna_hb = sum(1 for c in hb if c['nuc_type'] == 'DNA')
        row = 4 + i
        fill = 'F5F5F5' if row % 2 == 0 else 'FFFFFF'
        for col, val in enumerate([pdb_id, len(hb), rna_hb, dna_hb, len(nb), len(hb)+len(nb)], 1):
            cell = ws_sum.cell(row, col, val)
            data_cell(cell, fill, bold=(col==1), align='center' if col > 1 else 'left')
        ws_sum.row_dimensions[row].height = 20

    for i, w in enumerate([12, 12, 13, 13, 13, 10], 1):
        ws_sum.column_dimensions[get_column_letter(i)].width = w

    # ── Per-structure sheets ─────────────────────────────────────────────────
    for pdb_id, contacts in all_results.items():
        ws = wb.create_sheet(pdb_id)
        ws.sheet_view.showGridLines = False

        ws['A1'] = f'{pdb_id} — NUCPLOT Contacts'
        ws['A1'].font = mf(size=13, bold=True, color='1F3864')
        ws.merge_cells('A1:K1')
        ws['A1'].alignment = Alignment(horizontal='center', vertical='center')
        ws.row_dimensions[1].height = 24

        ws['A2'] = 'Source: NUCPLOT v1.0 + HBPLUS v3.2'
        ws['A2'].font = mf(size=10, italic=True, color='595959')
        ws.merge_cells('A2:K2')
        ws['A2'].alignment = Alignment(horizontal='center')
        ws.row_dimensions[2].height = 16

        def section(start_row, label, sec_fill, hdr_fill, data):
            ws.merge_cells(f'A{start_row}:K{start_row}')
            c = ws.cell(start_row, 1, label)
            c.fill = mfill(sec_fill)
            c.font = mf(size=10, bold=True, color='FFFFFF')
            c.alignment = Alignment(horizontal='center', vertical='center')
            ws.row_dimensions[start_row].height = 18
            start_row += 1
            for col, h in enumerate(COLS, 1):
                hdr(ws.cell(start_row, col, h), hdr_fill)
            ws.row_dimensions[start_row].height = 24
            start_row += 1
            sorted_data = sorted(data, key=lambda x: (x['nuc_type'], x['nuc_chain'], x['nuc_resnum']))
            for x in sorted_data:
                fill = 'DDEEFF' if x['nuc_type'] == 'RNA' else 'FFE8D0'
                vals = [x['contact_type'], x['prot_res'], x['prot_chain'], x['prot_resnum'],
                        x['prot_atom'], x['nuc_res'], x['nuc_chain'], x['nuc_resnum'],
                        x['nuc_atom'], x['nuc_type'], x['distance']]
                for col, val in enumerate(vals, 1):
                    cell = ws.cell(start_row, col, val)
                    data_cell(cell, fill, align='center' if col in [4,8,11] else 'left')
                    if col == 10:
                        cell.font = mf(bold=True, color='2F5597' if x['nuc_type']=='RNA' else 'C55A11')
                        cell.alignment = Alignment(horizontal='center', vertical='center')
                        cell.border = BORDER
                ws.row_dimensions[start_row].height = 15
                start_row += 1
            return start_row

        row = 3
        row = section(row, f"HYDROGEN BONDS ({len(contacts['H-bond'])})",
                      '375623', '4E7B43', contacts['H-bond'])
        row += 1
        row = section(row, f"NON-BONDED CONTACTS ({len(contacts['Non-bonded'])})",
                      '7F4623', 'A05030', contacts['Non-bonded'])

        for i, w in enumerate(COL_WIDTHS, 1):
            ws.column_dimensions[get_column_letter(i)].width = w
        ws.freeze_panes = 'A4'

    wb.save(out_path)
    print(f"\nExcel saved → {out_path}")


# ── CLI ───────────────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(
        description='Parse NUCPLOT .bond files and optionally export to Excel.'
    )
    parser.add_argument('bonds', nargs='+',
                        help='.bond files or result directories containing them')
    parser.add_argument('--out', default='contacts.xlsx',
                        help='Output Excel filename (default: contacts.xlsx)')
    parser.add_argument('--no-excel', action='store_true',
                        help='Skip Excel output, print summary only')
    args = parser.parse_args()

    # Resolve .bond files from args (files or directories)
    bond_files = []
    for arg in args.bonds:
        p = Path(arg)
        if p.is_dir():
            found = list(p.rglob('*.bond'))
            if not found:
                print(f"[WARN] No .bond files found in {p}")
            bond_files.extend(found)
        elif p.is_file() and p.suffix == '.bond':
            bond_files.append(p)
        else:
            # Try glob
            import glob
            matched = [Path(x) for x in glob.glob(arg)]
            bond_files.extend([m for m in matched if m.suffix == '.bond'])

    if not bond_files:
        print("No .bond files found.")
        sys.exit(1)

    all_results = {}
    for bf in sorted(bond_files):
        pdb_id = bf.stem  # filename without extension
        contacts = parse_bond_file(bf)
        all_results[pdb_id] = contacts
        print_summary(pdb_id, contacts)

    if not args.no_excel:
        write_excel(all_results, Path(args.out))


if __name__ == '__main__':
    main()
