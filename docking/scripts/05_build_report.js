const fs=require('fs');const d=require('docx');
const {Document,Packer,Paragraph,TextRun,ImageRun,Table,TableRow,TableCell,WidthType,ShadingType,AlignmentType,HeadingLevel,BorderStyle}=d;
const top=JSON.parse(fs.readFileSync('top10.json'));
const F='Calibri';
const img=(f,w,h)=>new Paragraph({alignment:AlignmentType.CENTER,spacing:{before:120,after:40},keepNext:true,children:[new ImageRun({type:'png',data:fs.readFileSync('fig/'+f+'.png'),transformation:{width:w,height:Math.round(w*h)}})]});
const cap=(b,t)=>new Paragraph({spacing:{after:160},children:[new TextRun({text:b,bold:true,size:18,font:F}),new TextRun({text:t,size:18,font:F,italics:true})]});
const P=(runs)=>new Paragraph({spacing:{after:120},alignment:AlignmentType.JUSTIFIED,children:(Array.isArray(runs)?runs:[runs]).map(r=>typeof r==='string'?new TextRun({text:r,size:22,font:F}):r)});
const B=t=>new TextRun({text:t,bold:true,size:22,font:F});
const H=t=>new Paragraph({heading:HeadingLevel.HEADING_1,children:[new TextRun(t)]});
const bd={style:BorderStyle.SINGLE,size:4,color:'B8C2CC'};const borders={top:bd,bottom:bd,left:bd,right:bd};
const cw=[700,2075,2075,2075,2075];
const cell=(t,i,o={})=>new TableCell({borders,width:{size:cw[i],type:WidthType.DXA},margins:{top:50,bottom:50,left:80,right:80},shading:{type:ShadingType.CLEAR,fill:o.fill||'FFFFFF'},children:[new Paragraph({alignment:AlignmentType.CENTER,children:[new TextRun({text:t,size:18,font:F,bold:!!o.bold,color:o.color})]})]});
const hdr=['Rank','Run 1\nHolo · targeted P_2','Run 2\nHolo · blind','Run 3†\nApo · targeted P_2','Run 4\nApo · blind'];
const rows=[new TableRow({tableHeader:true,children:['Rank','Run 1 · Holo, targeted P_2','Run 2 · Holo, blind','Run 3† · Apo, targeted P_2','Run 4 · Apo, blind'].map((t,i)=>cell(t,i,{bold:true,fill:'1B7F79',color:'FFFFFF'}))})];
for(let k=0;k<10;k++){const c=[String(k+1)];for(const r of['R1','R2','R3','R4']){const [id,v]=top[r][k];c.push(`${id}  (${v.toFixed(2)})`)}
 rows.push(new TableRow({children:c.map((t,i)=>{const is=i>0&&t.startsWith('134 ');return cell(t,i,{bold:is,fill:is?'DDF2E3':(k%2?'F5F7F9':'FFFFFF')})})}))}
const table=new Table({width:{size:9000,type:WidthType.DXA},columnWidths:cw,rows});
const kids=[
new Paragraph({spacing:{after:60},children:[new TextRun({text:'Structure-Based Docking of a 140-Compound Library against the TorC C-Terminal Pocket P_2',bold:true,size:34,font:F,color:'1B4F4B'})]}),
new Paragraph({spacing:{after:200},border:{bottom:{style:BorderStyle.SINGLE,size:8,color:'1B7F79',space:4}},children:[new TextRun({text:'Docking module report · Group F · E. coli O157:H7 TorC (UniProt P58359)',size:20,font:F,color:'55606B'})]}),
H('Abstract'),
P('TorC is a pentaheme c-type cytochrome whose C-terminal domain (TorC_C, residues 205–385) mediates electron transfer to TorA and regulatory signalling to TorS. We docked 140 small molecules against a holo (+5 heme c) and an apo TorC model, using targeted and blind protocols, to test whether the conserved surface pocket P_2 can be engaged independently of the heme cavities. Compound 134 ranked first in both targeted runs and is advanced to molecular dynamics (MD) in the holo–P_2 configuration.'),
H('1. Hypothesis and design'),
P(['Ligands that bind P_2 with high affinity in holo TorC, and that also favour P_2 in unbiased blind docking, would target a functional domain without relying on empty heme cavities. Four runs test this: (1) holo, targeted P_2; (2) holo, blind; (3) apo, targeted P_2, probing heme-independence; (4) apo, blind, a control in which the vacated heme sites should trap ligands non-specifically (Figure 1).']),
img('f1_workflow',600,301/1590),cap('Figure 1. ','Workflow from the AlphaFold model to the selected ligand.'),
H('2. Model preparation and validation'),
P(['TorC (390 residues) was modelled as a ',B('monomer'),' rather than a homodimer. The AlphaFold model has high confidence (mean pLDDT 91.4; TorC_C 93.4; P_2 residues 88.0) but contains no cofactors, although the native protein carries five hemes. Five heme c groups (HEC) were therefore added at the five CXXCH motifs (Cys48, 77, 138, 170, 329). In the resulting model, Cys–heme thioether distances are 1.6–2.0 Å and Fe–His(NE2) distances 1.8–1.9 Å. Heme modelling left TorC_C essentially unchanged (Cα RMSD 0.66 Å versus the AlphaFold model; 0.52 Å over P_2), so P_2 geometry does not depend on the cofactors.']),
img('f2_structure',540,906/1910),cap('Figure 2. ','(A) Holo model with the five hemes, P_2 and docked compound 134. (B) Compound 134 among P_2 residues.'),
P(['Validation (Figure 3) supports the model for docking. ERRAT gave an overall quality factor of ',B('99.47'),'. PROCHECK placed 93.7% of residues in core and 6.3% in allowed regions with none disallowed (G-factor 0.20; 0 errors, 5 warnings). MolProbity gave a score of 1.42, clashscore 6.38, 97.7% Ramachandran-favoured residues, 0.9% rotamer outliers and no Cβ deviations. Two weaknesses should be stated: Verify3D failed (68.97% of residues ≥ 0.1, below the 80% threshold), with the low-scoring stretch in the N-terminal region while TorC_C scores consistently positive; and WHATCHECK flagged 5 of 47 tests, including short interatomic distances (check 33) around the heme groups.']),
img('f3_validation',610,626/2086),cap('Figure 3. ','Structure-validation summary for the holo model.'),
H('3. Pocket analysis'),
P('Pocket prediction on both models identified P_2 as a shared site: 20 lining residues in each, 19 in common, with similar volume (456.8 versus 431.5 Å³) and depth (13.4 versus 12.9 Å). Removing the hemes opens large cavities, P_0 (3,014 Å³ versus 695 Å³ in holo) and P_1 (462 Å³ versus 656 Å³ in holo), which behave as expected as the traps in the apo control (Figure 4).'),
img('f4_pockets',560,667/1952),cap('Figure 4. ','Predicted pocket volumes and P_2 composition in holo and apo TorC.'),
H('4. Docking results'),
P(['All 140 compounds were docked with AutoDock Vina 1.2.7 (seed 1072026). Targeted boxes were 22 × 22 × 24 Å centred on P_2 (exhaustiveness 16); blind boxes were 40 × 74 × 44 Å (exhaustiveness 32). Best affinities are in Table 1 and Figure 5.']),
P([B('Run 1. '),'All 140 top poses lie in P_2 (mean −5.60 kcal/mol). Compound 134 is first (−7.43 kcal/mol), ahead of compound 22 (−7.15).']),
P([B('Run 2. '),'Blind docking did not converge on P_2: none of the 140 top poses sits there; 57% go to P_0, the rest to P_5, P_1 and P_8 (Figure 6). Compound 134 scores −7.45 here, but in P_5.']),
P([B('Run 3. '),'On checking, the apo receptor is in a different coordinate frame from the P_2 box, so the original box was offset by about 20 Å and sampled only the pocket edge. We therefore re-docked the 23 leading compounds with the box centred on apo P_2. Compound 134 scores −6.48 kcal/mol (5th of 23), with 18 of 19 heavy atoms contacting P_2; 96% of re-docked poses sit in P_2. This is about 1 kcal/mol weaker than holo, so P_2 binding is retained without heme but is not identical.']),
P([B('Run 4. '),'133 of 140 top poses (95%) fill the empty P_0 cavity, confirming it as the artefact site; compound 134 scores −9.15 (third).']),
img('f5_scores',560,766/1998),cap('Figure 5. ','(A) Best-affinity distributions per run, compound 134 starred. (B) Run 1 versus Run 4 scores (r = 0.82).'),
img('f6_localisation',360,637/1486),cap('Figure 6. ','Pocket occupied by each ligand’s best pose.'),
new Paragraph({spacing:{before:120,after:80},keepNext:true,children:[new TextRun({text:'Table 1. ',bold:true,size:18,font:F}),new TextRun({text:'Ten best ligands per run: compound number (best Vina affinity, kcal/mol). †Run 3 re-docked with the corrected box, 23 compounds only.',italics:true,size:18,font:F})]}),
table,
H('5. Selection and limitations'),
P(['We advance ',B('compound 134'),' ((Z)-2-[2-(2-fluorophenyl)vinyl]quinoline, ZINC000033248129, C17H12FN) with ',B('holo TorC at pocket P_2'),' to MD. It is first in both targeted runs, third in the apo control, and its pose contacts 11 P_2 residues (Gln262, Trp250, Asp385, Thr248, Phe263) more than 23 Å from any heme. Scores correlate across runs (r = 0.81–0.82), so this ranking is not run-specific.']),
P('Our hypothesis is partly supported: P_2 is conserved and heme-independent in geometry, targeted docking favours it, and the apo control behaves as predicted. The blind-docking prong is not supported, since P_0 outcompetes P_2, and Vina differences below about 1 kcal/mol, such as 134 versus 22, are within scoring error. MD must therefore test whether 134 remains stably bound in P_2.'),
];
const doc=new Document({styles:{default:{document:{run:{font:F,size:22}}},paragraphStyles:[{id:'Heading1',name:'Heading 1',basedOn:'Normal',next:'Normal',quickFormat:true,run:{font:F,size:26,bold:true,color:'1B7F79'},paragraph:{spacing:{before:200,after:80},keepNext:true,outlineLevel:0}}]},
sections:[{properties:{page:{margin:{top:1134,bottom:1134,left:1417,right:1417}}},children:kids}]});
Packer.toBuffer(doc).then(b=>fs.writeFileSync('/mnt/user-data/outputs/TorC_docking_report.docx',b));
