"""Build an IEEEtran journal manuscript from the reviewable Markdown source.

This is a document conversion only: it never fits models or evaluates data.
Pandoc parses prose and mathematics; explicit native IEEE tables and figures
replace article-class longtables. The resulting main.tex is editable on its own.
"""
from pathlib import Path
import copy
import json
import re
import subprocess

HERE = Path(__file__).resolve().parent

PREAMBLE = r"""% IEEE journal manuscript; scientific source snapshot recorded in README.md.
% Compile with pdfLaTeX, BibTeX, pdfLaTeX, pdfLaTeX (or latexmk -pdf).
\documentclass[journal,10pt,twocolumn]{IEEEtran}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{booktabs,array,tabularx}
\usepackage{cite}
\usepackage{courier}
\usepackage{xurl}
\usepackage[hidelinks]{hyperref}
\DeclareUnicodeCharacter{2212}{\ensuremath{-}}
\DeclareUnicodeCharacter{2264}{\ensuremath{\le}}
\DeclareUnicodeCharacter{2265}{\ensuremath{\ge}}
\DeclareUnicodeCharacter{00D7}{\ensuremath{\times}}
\DeclareUnicodeCharacter{03B5}{\ensuremath{\epsilon}}
\providecommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\newcolumntype{Y}{>{\raggedright\arraybackslash}X}
\newcommand{\code}[1]{\texttt{#1}}
\interdisplaylinepenalty=2500
% Explicit English minima also make builds independent of local format defaults.
\AtBeginDocument{\lefthyphenmin=2\righthyphenmin=3}
\hyphenation{regu-la-tory bio-logical micro-array transcrip-tion}
\hypersetup{pdftitle={A Controlled Evaluation of Graph Conditioned Evidence Weighting for Gene Regulatory Network Inference},pdfauthor={Tshepo Gobonamang, Okaile Marumo, Mavuna Sebapalo, Pendukeni Phalaagae, Dimane Mpoeleng},pdfsubject={Controlled GCEV evaluation and evidence-use diagnosis},pdfkeywords={gene regulatory networks, evidence weighting, source utility, controlled evaluation}}
\title{A Controlled Evaluation of Graph Conditioned Evidence Weighting for Gene Regulatory Network Inference}
\author{Tshepo~Gobonamang, Okaile~Marumo, Mavuna~Sebapalo, Pendukeni~Phalaagae, and Dimane~Mpoeleng%
\thanks{Corresponding author: Tshepo Gobonamang (e-mail: \href{mailto:tshepog@bac.ac.bw}{tshepog@bac.ac.bw}).}%
\thanks{T. Gobonamang, O. Marumo, M. Sebapalo, and P. Phalaagae are with Botswana School of Business Sciences, Gaborone, Botswana.}%
\thanks{D. Mpoeleng is with Botswana International University of Science and Technology, Palapye, Botswana.}}
\begin{document}
\maketitle
"""


def text_of(value):
    if isinstance(value, list):
        return ''.join(text_of(x) for x in value)
    if isinstance(value, dict):
        t, c = value.get('t'), value.get('c')
        if t == 'Str':
            return c
        if t in ('Space', 'SoftBreak', 'LineBreak'):
            return ' '
        if t in ('Strong', 'Emph', 'SmallCaps'):
            return text_of(c)
        if t == 'Code':
            return c[1]
        if t == 'Math':
            return c[1]
        if t in ('Para', 'Plain'):
            return text_of(c)
    return ''


def prepare_node(node):
    if isinstance(node, list):
        return [prepare_node(x) for x in node]
    if not isinstance(node, dict):
        return node
    if node.get('t') == 'Cite':
        citations = node['c'][0]
        if any(c['citationPrefix'] or c['citationSuffix'] for c in citations):
            raise ValueError('Citation prefix/suffix requires explicit conversion')
        return {'t': 'RawInline', 'c': ['latex', r'\cite{' + ','.join(c['citationId'] for c in citations) + '}']}
    if node.get('t') == 'Code' and len(node['c'][1]) > 24:
        return {'t': 'RawInline', 'c': ['latex', r'\path{' + node['c'][1] + '}']}
    return {k: prepare_node(v) for k, v in node.items()}


def main():
    source = HERE / 'source_ieee.md'
    ast = json.loads(subprocess.check_output(['pandoc', str(source), '-f', 'markdown', '-t', 'json']))
    version = ast['pandoc-api-version']

    def latex(blocks):
        doc = {'pandoc-api-version': version, 'meta': {}, 'blocks': prepare_node(blocks)}
        return subprocess.check_output(['pandoc', '-f', 'json', '-t', 'latex', '--wrap=none', '--no-highlight'], input=json.dumps(doc).encode()).decode().strip()

    def inline(items):
        return latex([{'t': 'Plain', 'c': items}])

    blocks = ast['blocks']
    output = []
    table_labels = {}
    figure_labels = {}
    pending_caption = None
    abstract_mode = False
    appendices = False
    equations = 0
    tables = 0
    figures = 0
    caption_notes = []

    for b in blocks:
        kind = b['t']
        txt = text_of(b)
        if kind == 'Header':
            level, attr, ins = b['c']
            heading = text_of(ins)
            if heading == 'Abstract':
                abstract_mode = True
                output.append(r'\begin{abstract}')
                continue
            if heading == 'References':
                break
            if heading == 'Supplementary information':
                appendices = True
                output.append(r'\appendices')
                continue
            clean = re.sub(r'^(?:\d+(?:\.\d+)*|S\d+)\s+', '', heading)
            unnumbered = {'Data and code availability': 'Data and Code Availability',
                          'Ethics and data use': 'Ethics and Data Use',
                          'Acknowledgment': 'Acknowledgment',
                          'Author contributions': 'Author Contributions',
                          'Competing interests': 'Competing Interests'}
            if heading in unnumbered:
                output.append(r'\section*{' + unnumbered[heading] + '}')
                continue
            hlevel = level - 1 if appendices else level
            command = {1: 'section', 2: 'subsection', 3: 'subsubsection', 4: 'paragraph'}[hlevel]
            output.append('\\' + command + '{' + inline([{'t':'Str','c':clean}]) + '}\\label{' + attr[0] + '}')
            continue
        if abstract_mode and kind == 'Para' and txt.startswith('Keywords:'):
            output.append(r'\end{abstract}')
            keys = re.sub(r'^Keywords:\s*', '', txt)
            output.append(r'\begin{IEEEkeywords}' + keys + r'\end{IEEEkeywords}')
            abstract_mode = False
            continue
        if kind == 'Para' and re.match(r'^(?:Supplementary )?Table (?:S?\d+|[A-Z][A-Z0-9_]*)\.', txt):
            if pending_caption:
                raise ValueError('Unconsumed table caption')
            match = re.match(r'^(?:Supplementary )?Table (S?\d+|[A-Z][A-Z0-9_]*)\.', txt)
            key = match.group(1)
            ins = b['c']
            if ins and ins[0]['t'] == 'Strong':
                title = re.sub(r'^(?:Supplementary )?Table (?:S?\d+|[A-Z][A-Z0-9_]*)\.\s*', '', text_of(ins[0]))
                notes = inline(ins[1:]).strip()
            else:
                title = txt[match.end():].strip()
                notes = ''
            pending_caption = (key, title, notes)
            caption_notes = []
            continue
        if kind == 'Table':
            if not pending_caption:
                raise ValueError('Every table needs its own labelled caption')
            key, title, notes = pending_caption
            label = 'tab:' + key.lower()
            table_labels[key] = label
            cells = b['c']
            rows = list(cells[3][1])
            for body in cells[4]:
                rows.extend(body[2])
                rows.extend(body[3])
            rows.extend(cells[5][1])
            n = len(cells[2])
            if key == '1':
                spec = '@{}p{0.15\\textwidth}Y@{}'
            elif key == 'S1':
                spec = '@{}p{0.17\\textwidth}p{0.17\\textwidth}p{0.26\\textwidth}Y@{}'
            elif key == '3':
                spec = '@{}p{0.18\\textwidth}Yrp{0.18\\textwidth}p{0.09\\textwidth}@{}'
            elif key == '4':
                spec = '@{}Yp{0.18\\textwidth}p{0.21\\textwidth}p{0.16\\textwidth}@{}'
            elif key in ('5','S2','S3'):
                spec = '@{}Yp{0.24\\textwidth}p{0.27\\textwidth}@{}'
            elif key == 'E2':
                spec = '@{}p{0.16\\textwidth}Yrp{0.23\\textwidth}@{}'
            else:
                spec = '@{}Y' + 'r'*(n-1) + '@{}'
            # Ragged text columns avoid stretched word spaces in compact headers.
            spec = re.sub(r'(?<![A-Za-z])p\{', lambda m:r'>{\raggedright\arraybackslash}p{', spec)
            t = [r'\begin{table*}[!tp]', r'\caption{' + inline([{'t':'Str','c':title}]) + '}',r'\label{' + label + '}',
                 r'\centering\footnotesize',r'\setlength{\tabcolsep}{4pt}',r'\renewcommand{\arraystretch}{1.15}',
                 r'\begin{tabularx}{\textwidth}{' + spec + '}',r'\toprule']
            for j,row in enumerate(rows):
                cols = [latex(cell[4]).replace('\n\n',' ') for cell in row[1]]
                if j == 0:
                    cols = [r'\textbf{' + x + '}' for x in cols]
                t.append(' & '.join(cols) + r' \\')
                if j == 0:
                    t.append(r'\midrule')
            t += [r'\bottomrule',r'\end{tabularx}']
            all_notes = ' '.join(x for x in [notes,*caption_notes] if x)
            if all_notes:
                t += [r'\par\smallskip\begin{minipage}{\textwidth}\footnotesize ' + all_notes + r'\end{minipage}']
            t.append(r'\end{table*}')
            output.append('\n'.join(t))
            pending_caption = None
            caption_notes = []
            tables += 1
            continue
        if pending_caption:
            caption_notes.append(latex([b]))
            continue
        if kind == 'Figure':
            caption = latex(b['c'][1][1])
            match = re.match(r'Figure (\d+)\.\s*', caption)
            if not match:
                raise ValueError('Expected numbered source figure caption')
            num = match.group(1)
            caption = caption[match.end():]
            images = []
            def find_images(x):
                if isinstance(x,dict):
                    if x.get('t')=='Image':images.append(x['c'][2][0])
                    for v in x.values():find_images(v)
                elif isinstance(x,list):
                    for v in x:find_images(v)
            find_images(b['c'][2])
            if len(images)!=1:
                raise ValueError('Expected one image per source figure')
            filename = Path(images[0]).with_suffix('.pdf').name
            if not (HERE/'figures'/filename).exists():
                raise ValueError('Missing figure '+filename)
            label = 'fig:' + num
            figure_labels[num] = label
            width = r'0.90\textwidth' if num=='1' else (r'0.95\textwidth' if num=='4' else r'\textwidth')
            output.append('\n'.join([r'\begin{figure*}[!tp]',r'\centering',r'\includegraphics[width='+width+']{figures/'+filename+'}',r'\caption{'+caption+'}',r'\label{'+label+'}',r'\end{figure*}']))
            figures += 1
            continue
        if kind == 'Para' and len(b['c'])==1 and b['c'][0]['t']=='Math' and b['c'][0]['c'][0]['t']=='DisplayMath':
            equations += 1
            math = b['c'][0]['c'][1].strip()
            math = re.sub(r'\n\s*\n', '\n', math)
            output.append(r'\begin{equation}\label{eq:'+str(equations)+'}\n'+math+'\n'+r'\end{equation}')
            continue
        output.append(latex([b]))

    body = '\n\n'.join(output)
    # Native references follow IEEE's automatic Roman table/section numbers.
    for key,label in sorted(table_labels.items(),key=lambda x:-len(x[0])):
        body=re.sub(r'(?:Supplementary )?Table '+re.escape(key)+r'\b',lambda m:r'\mbox{Table~\ref{'+label+'}}',body)
    for key,label in figure_labels.items():
        body=re.sub(r'Figure '+key+r'\b',lambda m:r'\mbox{Fig.~\ref{'+label+'}}',body)
    body=body.replace('Sections 3.6 and 3.8',r'Sections~\ref{synthetic-selection-endpoints-and-uncertainty} and~\ref{matched-k562-prediction-and-source-action-audit}')
    body=body.replace(r'\(Q_{\mathrm{label}}=3G(G+2)\)',r'\mbox{\(Q_{\mathrm{label}}=3G(G+2)\)}')
    body=body.replace(r'\section{Introduction}\label{introduction}'+'\n\nGene ',r'\section{Introduction}\label{introduction}'+'\n\n'+r'\IEEEPARstart{G}{ene} ')
    # A line emitted as a two-character \n is never valid document content.
    body=body.replace('}\\n', '}\n')
    result=PREAMBLE+'\n'+body+'\n\n'+r'\bibliographystyle{IEEEtran}'+'\n'+r'\bibliography{references}'+'\n'+r'\end{document}'+'\n'
    (HERE/'main.tex').write_text(result)
    print(json.dumps({'source_words':len(source.read_text().split()),'tables':tables,'figures':figures,'display_equations':equations,'tex':str(HERE/'main.tex')}))


if __name__=='__main__':
    main()
