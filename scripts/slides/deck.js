const $=id=>document.getElementById(id), stage=$('stage')
const teal='#00866A', rust='#D34016', ink='#000', grey='#BBB', purple='#6823B8'
const contrast=['genotype_control','genotype_LPS','LPS_WT','LPS_KO','interaction']
const names=['KO vs WT, control','KO vs WT, LPS','LPS in WT','LPS in KO','Interaction']
const sets=['HYPOXIA','GLYCOLYSIS','INFLAMMATORY_RESPONSE'].map(x=>'HALLMARK_'+x)
const titles=['Hypoxia','Glycolysis','Inflammation']
const fmt=(v,k=2)=>Number(v).toFixed(k).replace('-','−')
const int=v=>v.toLocaleString('en-US')
const prob=v=>v==null?'Unavailable':+v===0?'Below precision':+v<.001?Number(v).toExponential(1):Number(v).toPrecision(3)
const titleList=[]
const lead=s=>div(s,'lead')
const key=(colour,label)=>'<b class="key" style="--key:'+colour+'">'+label+'</b>'
const terms=(...rows)=>div(rows.map(([name,description])=>div(tag('b',name)+tag('span',description))).join(''),'concepts')
const reading=s=>div(s,'reading')
const gridDots=colour=>svg(125,28,[26,62,98].map(x=>dot(x,14,9,colour)).join(''),'Three libraries')

const tag=(t,s,c='')=>'<'+t+' class="'+c+'">'+s+'</'+t+'>'
const div=(s,c)=>tag('div',s,c),split=(a,b,c='')=>div(div(a)+div(b),'split '+c)
const p=s=>tag('p',s), sub=s=>div(s,'sub'),big=s=>div(s,'big'),rule=s=>div(s,'rule')
const table=(head,rows,c='')=>tag('table',tag('thead',tag('tr',head.map(v=>tag('th',v)).join('')))+tag('tbody',rows.map(r=>tag('tr',r.map(v=>tag('td',v)).join(''))).join('')),c)
const flow=(...a)=>div(a.map(([b,s])=>div(tag('b',b)+tag('span',s))).join(''),'flow')
const select=(id,label,values)=>'<label>'+label+' <select id="'+id+'">'+values.map(x=>tag('option',x)).join('')+'</select></label>'
const svg=(w,h,s,label)=>'<svg viewBox="0 0 '+w+' '+h+'" role="img" aria-label="'+label+'">'+s+'</svg>'
const line=(x,y,x2,y2,color=grey,width=1,dash='')=>'<line x1="'+x+'" y1="'+y+'" x2="'+x2+'" y2="'+y2+'" stroke="'+color+'" stroke-width="'+width+'" stroke-dasharray="'+dash+'"/>'
const txt=(x,y,s,size=18,anchor='middle',color=ink)=>'<text x="'+x+'" y="'+y+'" font-size="'+size+'" text-anchor="'+anchor+'" style="fill:'+color+'">'+s+'</text>'
const info=t=>t?' data-tip="'+t+'" tabindex="0" aria-label="'+t+'"':''
const dot=(x,y,r,col,t)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+col+'"'+info(t)+'/>'
const box=(x,y,w,h,c,t)=>'<rect stroke="black" stroke-width="0.7" x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" fill="'+c+'"'+info(t)+'/>'
const legend=div('<strong>WT</strong><b class="ko">KO</b>','legend')
let part='01   /   Study design'
function slide(title,body,source,theme=''){
 titleList.push(title)
 stage.insertAdjacentHTML('beforeend',tag('section',tag('header',part+'<span>HIF1A &nbsp; / &nbsp; GSE131364</span>')+(theme==='coverPage'?body:tag('h2',title)+div(body,'body'))+tag('footer',source.replaceAll('  ·  ','  /  ')+'<b>'+String(titleList.length).padStart(2,'0')+'</b>'),theme==='coverPage'?'dark':theme))
}
function heat(cover){
 const rows=D.heatmap_values
 let a='',w=cover?37:28,h=cover?15:13.5,x=cover?20:122,y=cover?25:48
 rows.forEach((r,i)=>{
  if(!cover)a+=txt(x-11,y+i*h+11,r.gene,14,'end')
  Object.entries(r).slice(1).forEach(([n,v],j)=>{
   const value=Math.min(1,Math.abs(+v)/1.8)
   const color=v>0?'rgba(241,67,6,'+value+')':'rgba(98,24,196,'+value+')'
   a+=box(x+j*w+Math.floor(j/3)*7,y+i*h,w,h,color,cover?'':r.gene+' · '+n+' · z = '+fmt(v))
  })
 })
 if(!cover)['WT ctrl','KO ctrl','KO LPS','WT LPS'].forEach((s,i)=>a+=txt(164+i*91,32,s,15))
 return svg(510,cover?504:470,a,'Row-standardised expression of 30 selected genes in 12 libraries')
}
slide('Hif1a and the macrophage response to LPS',div(div('<h1><em>Hif1a</em> and the<br>macrophage<br>response to LPS</h1>'+'<br><strong>Debaditya Chatterjee</strong>')+heat(true),'cover'),'GSE131364  ·  12 RNA-seq libraries  ·  Heatmap from thesis Figure 5  ·  © 2026 Debaditya Chatterjee. All rights reserved.','coverPage')
function geneLines(g,w=510,h=290){
 const r=D.examples[g], vals=[0,r[0],r[2],r[0]+r[3]]
 let min=Math.floor(Math.min(...vals)), max=Math.ceil(Math.max(...vals))
 let y=v=>h-53-(v-min)*(h-96)/(max-min),a=''
 for(let i=min;i<=max;i+=Math.ceil((max-min)/4))a+=line(57,y(i),w-42,y(i))+txt(42,y(i)+6,i,17,'end')
 ;[0,1].forEach(j=>{
  let col=j?rust:teal,v=vals[j],u=vals[j+2]
  a+=line(92,y(v),w-90,y(u),col,4)+dot(92,y(v),7,col,g+' · '+fmt(v))+dot(w-90,y(u),7,col,g+' · '+fmt(u))+txt(w-74,y(u)+6,j?'KO':'WT',18,'start',col)
 })
 return svg(w,h,a+txt(92,h-16,'Control')+txt(w-90,h-16,'LPS')+txt(w/2,22,g,23),g+' fitted log2 differences from WT control')
}

slide('What changes when macrophages encounter LPS?',p('Macrophages are immune cells that respond to lipopolysaccharide (LPS), a bacterial signal. They change inflammatory gene expression and how they use energy.')+flow(['Stimulus','Macrophages receive LPS for 18 hours.'],['Regulation','The Hif1a gene encodes HIF-1α, a protein that helps cells adjust gene expression to oxygen levels and inflammation.'],['Measurement','Bulk RNA sequencing measures relative RNA levels across all cells in each culture.'])+rule('<h3>How does the response vary by <em>Hif1a</em> genotype?</h3>We compare RNA levels before and after LPS exposure, then ask which genes and groups of genes account for the difference.'),'Thesis §1  ·  Background and rationale  ·  GSE131364')
slide('What did the researchers compare?',split(table(['Genotype','Control','LPS, 18 h'],[['<strong>WT</strong>',gridDots(teal),gridDots(teal)],['<b>KO</b>',gridDots(rust),gridDots(rust)]])+rule('Each dot is one RNA sample prepared for sequencing (a library). The macrophages came from mouse bone marrow. Treated cultures received 100 ng/ml LPS.'),p(key(teal,'WT')+' is the comparison group. These mice carry the Cre enzyme (Lyz2Cre).')+p(key(rust,'KO')+' is the conditional knockout group. In these mice, Cre targets the floxed <em>Hif1a</em> gene.')+sub('The study reports three mice per genotype. We cannot tell which samples shared a mouse across treatments, so the model treats libraries as independent.')),'Thesis Figure 1 and Table 1  ·  metadata/samples.tsv  ·  GSE131364  ·  Single-end reads')
slide('A lower RNA level can have two explanations',
 lead('Imagine that a gene has less RNA in knockout cells after LPS. Did the cells start lower, respond less, or both?')+
 split(table(['Illustrative RNA level','Control','After LPS'],[['WT',10,40],['KO, lower start',5,20],['KO, weaker response',10,20]]),
 p('<b>Lower start.</b> Both groups increase fourfold. The initial difference persists.')+
 p('<b>Weaker response.</b> Both start at ten. WT increases fourfold, while KO only doubles.'),'equal')+
 reading('The two KO examples finish at the same level. A baseline sample tells them apart.'),
 'Illustrative units only. These are teaching examples, separate from the measured data.')
slide('How to read a change in RNA abundance',
 split(table(['Log₂ change','Relative RNA level'],[['−2','One quarter'],['−1','Half'],['0','Unchanged'],['+1','Double'],['+2','Four times as much']]),
 p('Each step up the log₂ scale means a doubling. Each step down means a halving.')+
 p('To measure a response, compare each group with its own unstimulated baseline.')+
 sub('On the next graphs, both groups use WT control as the reference for height. The slope shows the change within each group.'),'equal'),
 'Thesis §2.4 and Table 10  /  A fold change is a ratio of expression levels.')
slide('Two genes tell different stories after stimulation',split(geneLines('Cxcl5')+p('<em>Cxcl5</em> rises by <strong>6.83</strong> log₂ units in WT and <b class="ko">3.96</b> in KO. The induction is weaker in KO.'),geneLines('Ccrl2')+p('<em>Ccrl2</em> rises by <strong>1.53</strong> and <b class="ko">1.52</b>. The lower KO expression was already present at baseline.'),'equal')+sub('Each plot shows estimated log₂ expression relative to WT control. Compare the slopes within each plot. The vertical scales differ.'),'Thesis Figure 16c  ·  Ordinary DESeq2 estimates  ·  KO denotes conditional knockout')
part='02   /   From reads to counts'
slide('From cells to a gene count',
 lead('The sequencer reads short pieces of RNA-derived material. Each sequence is called a read.')+
 flow(['Read','Which letters did the sequencer record?'],['Alignment','Where does that sequence match the mouse genome?'],['Gene count','Can the aligned read be assigned to a particular gene?'])+
 rule('A read can match one place in the genome and still fall outside an annotated gene. This is why the mapping rate and the number of reads assigned to genes answer different questions.'),
 'Thesis §2.1  /  Sequencing, alignment and gene-level counting')
slide('Which measurements enter the analysis?',flow(['Read quality','FastQC assessed sequence quality and composition.'],['Processing','Lengths suggest that ten libraries had their reads shortened (trimmed).'],['Alignment','STAR mapped reads to the GRCm39 mouse genome.'],['Counting','featureCounts assigned exonic reads to genes.'])+rule('<strong>The workflow starts from the table of whole-number counts, one column per library.</strong>')+flow(['40,840 genes','Check sample identifiers, duplicates and counts.'],['16,142 retained','Estimate group averages and make five comparisons (contrasts).'],['Genes and pathways','Link the estimates to gene sets, individual samples and thesis figures.']),'Thesis Figure 2  ·  Upstream processing on BlueBEAR  ·  data/counts.tsv.gz  ·  prepare.R')
slide('Which sample did the third KO control come from?',split(table(['KO control 3','Run accession'],[['Filename','<b class="ko">SRR9074429</b>'],['Read header','SRR9074432'],['Archive record','SRR9074432'],['Sample list used','<strong>SRR9074432</strong>']])+rule('The filename points to WT control 3. The identifier inside the sequencing file agrees with the archive on the KO sample.'),p('One count file also contained two identical WT control columns. Keeping both would count the same evidence twice.')+p('The analysis uses twelve distinct columns. The other ten agreed between files.')+sub('The supplement records the exception. Raw headers and private logs remain outside the package.')),'Supplement S1  ·  identity_exception.tsv  ·  metadata/source/ena_selected_runs.tsv')
function mapping(){
 const rows=D.alignment_summary.slice().sort((a,b)=>b.unique_percent-a.unique_percent)
 let a=''
 for(let i=84;i<=90;i++)a+=line(164+(i-84)*70,14,164+(i-84)*70,401)+txt(164+(i-84)*70,426,i+'%',16)
 rows.forEach((r,i)=>{
  let y=27+i*33,x=164+(r.unique_percent-84)*70
  a+=txt(145,y+6,r.sample.slice(6).replace('unstim','ctrl').replace('stim','LPS'),17,'end')+dot(x,y,7,r.sample.includes('WT')?teal:rust,r.input_reads+' reads · '+r.unique_percent+'% unique')+txt(x+13,y+6,r.unique_percent,16,'start')
 })
 return svg(660,449,a,'Percentage of input reads mapped uniquely by STAR')
}
slide('Unique mapping rates are lower in all KO libraries',split(mapping(),legend+p('WT libraries span 89.14–89.93%. KO libraries span 84.53–87.71%. Fewer KO reads matched a single location. Technical differences may contribute.')+p('Each archive run averages 76 bases per read. Two WT controls retain that length and the original totals. The other ten average 74–75 bases.')+sub('These lengths suggest uneven trimming. The logs cannot establish the cause of the mapping difference.')),'Thesis Figure 3a and Table 2  ·  STAR uniquely mapped reads / input reads  ·  S1 processing.tsv')
slide('Quality checks shape the gene set',split(div(big('40,840')+'genes in the count matrix'+rule(big('16,142')+'genes with at least ten reads in at least three libraries.')),p('All twelve passed the check on individual base quality. FastQC flagged repeated sequences in all twelve and unusual base composition in eleven.')+p('Direct count import recovered six genes with missing spreadsheet values. All six pass the expression filter.')+sub('Dst, Neb, Ttn, Syne1, Mycbp2 and Huwe1. A different rule, more than 45 reads in total, keeps 17,370 genes. It can admit a gene expressed in just one sample.')),'S1 sample_qc.tsv  ·  history/gene_filter_ledger.tsv  ·  All twelve libraries retained')
const panel=(key,alt)=>'<img class="panel" alt="'+alt+'" src="data:image/png;base64,'+D.panels[key]+'">'
slide('How does variability change with expression?',split(panel('dispersion','Gene-wise and final estimates against mean normalised counts'),p('At low counts, individual dispersion estimates vary widely. The red curve shows the trend across genes.')+p('DESeq2 draws estimates towards this trend. The blue points show the final values.')+sub('Of 16,142 genes, 162 retained their individual estimates as high-dispersion outliers.')),'Thesis Figure 3b  ·  S2 dispersion.tsv  ·  Both axes use logarithmic scales')
part='03   /   Expression patterns'
slide('Two components capture most of the variation',split(panel('scree','Variance explained by the twelve components'),big('99.04%')+p('of the variance in the 500 most variable genes lies along the first two axes.')+p('The third component accounts for 0.70%. Each subsequent component accounts for less than 0.10%.')+sub('The next plots locate each library on those first two axes.')),'Thesis Figure 4a  ·  S2 PCA_variance.tsv')
function pca(){
 const X=v=>355+v*9.2,Y=v=>203-v*15
 let a=line(28,203,680,203)+line(355,12,355,395)
 for(let i=-30;i<=30;i+=10)a+=txt(X(i),222,i,15)
 for(let i of [-10,-5,5,10])a+=txt(345,Y(i)+5,i,15,'end')
 for(let r of D.PCA_label_layout){
  let x=X(r.PC1),y=Y(r.PC2),u=X(r.label_x),v=Y(r.label_y),col=r.genotype==='WT'?teal:rust
  a+=line(x,y,u,v,col)+txt(u+(r.label_hjust==1?-5:5),v+6,r.sample_id,16,r.label_hjust==1?'end':'start',col)+dot(x,y,4.5,col,r.sample_id+' · PC1 '+fmt(r.PC1)+' · PC2 '+fmt(r.PC2))
 }
 return svg(700,458,a+txt(350,443,'PC1   ·   94.13%')+txt(360,17,'PC2   ·   4.91%',16,'start'),'PC1 separates treatment and PC2 separates genotype')
}
slide('How similar are the twelve samples?',
 split(terms(['One point','One library, summarising the same 500 genes in every sample.'],['Nearby points','Similar expression patterns on the two axes shown.'],['Separated groups','A difference worth investigating. The plot alone cannot tell us its cause.']),
 p('Principal component analysis (PCA) condenses hundreds of measurements into a map.')+
 p('The horizontal axis captures the most variation. The vertical axis captures the largest remaining pattern at right angles to the first axis.')+
 sub('Variance stabilisation reduces the dependence of variability on RNA abundance before comparing samples.'),'equal'),
 'Thesis Figure 4b  /  The map uses the 500 most variable genes.')
slide('The clearest separation is between control and LPS',split(pca(),big('94.13%')+p('of the variation lies along the horizontal axis. Controls cluster on the left and LPS samples on the right.')+p('The vertical axis separates KO from WT and accounts for another 4.91%.')+sub('These percentages describe the 500 most variable genes after variance stabilisation. Each dot is one sample.')),'Thesis Figure 4b  ·  VST with blind = FALSE  ·  S2 PCA_label_layout.tsv')
slide('How to read a heatmap',
 split(div('<h3>One row, one gene</h3>')+
 svg(495,153,[-1.5,-.75,0,.75,1.5].map((v,i)=>box(8+96*i,26,96,62,v<0?'rgba(98,24,196,'+(-v/1.7)+')':'rgba(241,67,6,'+(v/1.7)+')')+txt(56+96*i,114,(v>0?'+':'')+v,21)).join(''),'Illustrative within-gene z scores from low to high')+
 sub('Example row scores. White is the average for that gene across the samples.'),
 p('Compare colours <strong>along a row</strong> to see which samples have more or less RNA for one gene.')+
 p('Each gene has its own average and spread. Two orange squares on different rows can represent very different amounts of RNA.')+
 sub('The row score, or z score, counts standard deviations from that gene’s average.'),'equal'),
 'Thesis §2.5  /  Example colour scale for Figure 5')
slide('Selected genes separate the stimulated groups',split(heat(false),p('Follow a row from left to right to compare one gene across twelve samples. These 30 genes showed some of the clearest differences between genotypes after LPS.')+p(''+key(purple,'Purple')+' marks lower expression than that gene’s average. '+key('#EF4805','Orange')+' marks higher expression.')+sub('Rows show standardised values after variance stabilisation (VST). We ranked genes by adjusted P, then by the size of the shrunken effect and gene name. Selection favours visible differences.'),'equal'),'Thesis Figure 5  ·  S2 heatmap_values.tsv  ·  Colours show variation within each row')

part='04   /   Testing the response'
slide('Five comparisons separate baseline from response',split(table(['Comparison','Question'],[
['KO vs WT at baseline','Where do the groups start?'],['KO vs WT after LPS','Where do they finish?'],['LPS in WT','How does WT respond?'],['LPS in KO','How does KO respond?'],['Interaction','How do responses differ?']],'prose')+rule('<code>~ genotype * treatment</code>'),p('The first two questions compare groups at a single time. The next two compare LPS with the control within each genotype.')+sub('The final comparison asks whether LPS has a different effect in the two groups. This difference in responses is called the interaction.')),'Thesis §2.4  ·  config/modern-analysis.json  ·  DESeq2 1.52.0')
slide('How much weaker is the Cxcl5 response in KO?',split(geneLines('Cxcl5',550,367)+sub('Fitted log₂ expression relative to WT control'),p('Both groups make more Cxcl5 RNA after LPS. Subtract the WT change from the KO change, using each group’s own baseline.')+div('<b class="ko">3.96</b> − <strong>6.83</strong> = −2.87','eq')+rule('The fold increase in WT is about 7.3 times that in KO. The interaction test gives an adjusted P of 0.00013.')+sub('Resting samples had only 1–6 reads. The nominal 95% interval for the interaction spans −4.16 to −1.58.'),'equal'),'Thesis §3.6  ·  Interaction = (KO LPS − KO control) − (WT LPS − WT control) on the log₂ scale')
slide('What makes a difference convincing?',
 terms(['Effect size','How large is the change? A log₂ change of one means a twofold increase.'],
 ['Uncertainty','How precisely can we estimate it? More variation between samples makes a small difference harder to distinguish from noise.'],
 ['Adjusted P value','When testing thousands of genes, some look different by chance. Benjamini–Hochberg (BH) adjustment accounts for the number of tests.'])+
 rule('At a cutoff of 0.05 the procedure aims to keep the expected proportion of false discoveries among the reported genes at or below 5%, under its assumptions.'),
 'Thesis §2.4  /  The adjusted P value does not give the probability that an individual finding is false.')
slide('A detectable change may still be small',
 split(table(['Question','KO vs WT after LPS'],[['Any difference?','6,544 genes'],['More than twofold?','191 genes']])+
 rule('Both counts use the same samples and the same 0.05 adjusted P cutoff.'),
 p('<b>The ordinary test</b> asks whether a gene differs from zero change. A small, precise change can pass.')+
 p('<b>The effect-threshold test</b> asks for evidence of more than a doubling or a reduction to less than half. It sets a higher bar for the size of the change.'),'equal'),
 'Thesis Table 3  /  The appropriate size threshold depends on the biological question.')
slide('How many genes meet the statistical threshold?',split('<div id="bars"></div>'+div('<label for="cut">BH cutoff</label><input type="range" id="cut" min="1" max="50" value="50" aria-label="Adjusted P cutoff in thousandths">'+select('test','Test',['Any difference','Absolute effect > 1']),'ctrl'),'<div id="totals" aria-live="polite"></div>'+sub('The cutoff applies to previously calculated Benjamini–Hochberg (BH) adjusted P values. The model and its initial filtering stay fixed.')),'Thesis Table 3  ·  Full results from ten hypothesis tables  ·  Missing adjusted values excluded')
function bars(){
 const k=+$('cut').value,t=$('test').selectedIndex,ns=D.results.map(r=>r[t][k-1])
 const m=t?2500:12000
 let a=txt(12,22,(t?'Absolute log₂ effect above one':'Difference from zero')+'   ·   BH-adjusted P < '+(k/1000).toFixed(3),21,'start')
 ns.forEach((n,i)=>{
  let y=66+i*60,w=n/m*380
  a+=txt(186,y+7,names[i],19,'end')+box(202,y-14,380,28,'#f1f1f1')+box(202,y-14,w,28,['#AB308B','#7621B1',teal,rust,'#E9A000'][i])+txt(595,y+7,int(n),19,'start')
 })
 $('bars').innerHTML=svg(675,347,a,'Discoveries by contrast')
 $('totals').innerHTML=big(int(ns[1]))+p('genes differ under LPS.')+big(int(ns[4]))+p('genes show a difference in response.')
}
$('cut').oninput=$('test').onchange=bars
bars()
slide('Strong evidence for a large effect is rarer',table(['Contrast','Any difference','Absolute log₂ effect > 1','Lower','Higher'],[
 ['KO vs WT, control','1,436','29','15','14'],['KO vs WT, LPS','6,544','191','141','50'],['LPS in WT','10,527','2,264','1,074','1,190'],['LPS in KO','11,208','2,351','1,239','1,112'],['Interaction','3,926','78','71','7']])+rule('The last two columns give the direction of the large effects. The test asks whether the true effect exceeds one log₂ unit in size, allowing for uncertainty. Simply counting estimates above that cutoff would give a different answer.'),'Thesis Table 3  ·  BH adjusted P < 0.05 within each contrast and hypothesis')
slide('How to read the response plot',
 split(svg(500,392,line(62,329,463,329,ink,2)+line(62,329,62,23,ink,2)+line(62,329,432,30,ink,2,'7 6')+
 dot(142,107,9,teal)+txt(155,87,'Stronger in KO',20)+dot(235,189,9,'#7D25BC')+
 txt(213,151,'Equal responses',20)+dot(321,262,9,rust)+txt(323,299,'Weaker in KO',20)+
 txt(255,370,'Increase in WT',22)+txt(72,25,'Increase in KO',20,'start'),'Examples of increases on either side of the equality line'),
 p('Each point on the next plot represents one gene. Its horizontal position shows the WT response. Its height shows the KO response.')+
 p('On the diagonal, the changes match. A point below it means a smaller increase or a more negative change in KO.')+
 sub('This sketch illustrates increases. In the data, either response can also be negative.'),'equal'),
 'Reading guide to thesis Figure 8  /  Illustrative locations only')
slide('Genes near the diagonal respond similarly',split('<canvas id="cloud" width="1190" height="928" style="width:100%;display:block" aria-label="WT versus KO treatment effects"></canvas>',div(select('gene','Gene',Object.keys(D.examples)),'ctrl')+'<div id="readout"></div>'+sub('The vertical gap from the diagonal is the interaction. Below the line, KO responds less positively. The ring marks the selected gene.<br>'+key(teal,'BH-adjusted P < 0.05')+'<br>'+key('#999','Other tested genes')+'<br>'+key(rust,'No adjusted P')+'')),'Thesis Figure 8  ·  16,142 genes  ·  Horizontal axis = WT response  ·  Vertical axis = KO response')
const cv=$('cloud'),ctx=cv.getContext('2d')
const lo=Math.floor(Math.min(...D.scatter.flatMap(r=>r.slice(1,3)))),hi=Math.ceil(Math.max(...D.scatter.flatMap(r=>r.slice(1,3))))
const X=x=>105+390*(x-lo)/(hi-lo),Y=y=>403-390*(y-lo)/(hi-lo)
function cloud(){
 const g=$('gene').value,r=D.examples[g]
 ctx.setTransform(2,0,0,2,0,0)
 ctx.clearRect(0,0,595,464)
 ctx.font='17px "Times New Roman"';ctx.fillStyle=ink;ctx.strokeStyle=grey
 for(let j=5*Math.ceil(lo/5);j<=hi;j+=5){
  ctx.beginPath();ctx.moveTo(X(j),13);ctx.lineTo(X(j),403);ctx.moveTo(105,Y(j));ctx.lineTo(495,Y(j));ctx.stroke()
  ctx.fillText(j,X(j)-6,425);ctx.fillText(j,75,Y(j)+5)
 }
 ctx.fillText('WT response (log₂)',237,452)
 ctx.save();ctx.rotate(-Math.PI/2);ctx.fillText('KO response (log₂)',-272,49);ctx.restore()
 ctx.strokeStyle=ink;ctx.setLineDash([5,4]);ctx.beginPath();ctx.moveTo(105,403);ctx.lineTo(495,13);ctx.stroke();ctx.setLineDash([])
 for(let [,x,y,q] of D.scatter){
  ctx.fillStyle=q==null?'#DA410692':q<.05?'#008664B8':'#70707070'
  ctx.fillRect(X(x)-1,Y(y)-1,2.4,2.4)
 }
 const x=X(r[2]),y=Y(r[3])
 ctx.lineWidth=2;ctx.beginPath();ctx.arc(x,y,7,0,Math.PI*2);ctx.stroke()
 ctx.beginPath();ctx.moveTo(x+6,y-5);ctx.lineTo(x+56,y-52);ctx.stroke();ctx.lineWidth=1
 ctx.fillStyle=ink;ctx.font='bold 19px "Times New Roman"';ctx.fillText(g,x+57,y-55)
 $('readout').innerHTML=tag('h3',g)+table(['Log₂ effect','Estimate'],[['WT response',fmt(r[2])],['KO response',fmt(r[3])],['Interaction',fmt(r[4])]],'dense')+p('Interaction BH-adjusted P = '+prob(r[5]))
}
$('gene').onchange=cloud
cloud()
slide('What do the individual samples tell us?',
 terms(['Dots','Each point represents one library. A wider spread within a group signals more variability.'],
 ['Lines','The lines join group averages. They do not follow the same mouse across treatments.'],
 ['Intervals','A 95% confidence interval shows the precision of the estimated effect. A wide interval leaves more possible effect sizes consistent with the data.'])+
 rule('The graph shows log₂ of the normalised count plus one. The estimates come from the count model. Small differences between plotted averages and fitted effects are expected.'),
 'Thesis Figures 14b, 15b and 16b  /  The Wald intervals describe individual effects without adjusting for the number of genes examined.')
slide('Individual libraries clarify the group averages',split('<div id="samples"></div>'+legend,div(select('which','Gene',['Cxcl5','Ccrl2','Tpi1','Ldha','Pdk1','Pgk1','Il1r1','Rgs1','Klf6','Tnfrsf9','Ero1a','P4ha1','Slc16a3']),'ctrl')+'<div id="effect"></div>'+sub('Dots are individual libraries. Lines connect means of log₂(normalised count + 1). The table gives model estimates with nominal 95% Wald intervals.')),'Thesis Figures 14b–16c  ·  Supplement S3  ·  The lines connect group means across treatments without assuming matched donors')
function samples(){
 const g=$('which').value,rows=D.driver_sample_expression.filter(r=>r.gene===g)
 let min=Math.floor(Math.min(...rows.map(r=>+r.log2_count))),max=Math.ceil(Math.max(...rows.map(r=>+r.log2_count)))
 const y=v=>356-(v-min)*294/(max-min)
 let a=txt(15,25,g+'   /   log₂(normalised count + 1)',20,'start')
 for(let i=min;i<=max;i+=Math.ceil((max-min)/6))a+=line(60,y(i),604,y(i))+txt(47,y(i)+5,i,16,'end')
 for(let j=0;j<2;j++){
  let col=j?rust:teal,means=[],dots=''
  for(let k=0;k<2;k++){
   let part=rows.filter(r=>r.genotype===(j?'KO':'WT')&&r.treatment===(k?'LPS':'control'))
   let x=140+310*k+55*j
   means.push([x,y(part.reduce((s,r)=>s+Number(r.log2_count),0)/3)])
   part.forEach((r,l)=>dots+=dot(x+14*(l-1),y(+r.log2_count),6,col,r.sample_id+' · '+fmt(r.normalized_count,1)+' normalised counts'))
  }
  a+=line(...means.flat(),col,3)+dots
 }
 $('samples').innerHTML=svg(620,407,a+txt(167,393,'Control')+txt(477,393,'LPS'),'Sample expression for '+g)
 const es=D.driver_effects.filter(r=>r.gene===g&&[0,1,4].includes(contrast.indexOf(r.contrast)))
 $('effect').innerHTML=tag('h3',g)+table(['Contrast','Effect [95% CI]'],es.map(r=>[names[contrast.indexOf(r.contrast)],fmt(r.log2FoldChange)+' ['+fmt(r.Wald_lower_95)+', '+fmt(r.Wald_upper_95)+']']),'dense')+'<br>'
}
$('which').onchange=samples
samples()
slide('Inflammatory genes vary in their response',table(['Gene','LPS in WT','LPS in KO','KO vs WT, LPS','Interaction','Interaction BH-adjusted P'],['Cxcl5','Ccrl2','Cxcl1','Cxcl2','Cxcl3','Il1b'].map(g=>{let r=D.examples[g];return [tag('em',g),...[2,3,1,4].map(i=>fmt(r[i])),prob(r[5])]}))+rule('<em>Il1b</em> increases strongly in both genotypes. Its interaction estimate is small and uncertain. Omitting WT control 1 barely changes the stimulated difference but cuts its standard error from 0.189 to 0.067.'),'Thesis Table 5 and §4.3  ·  Unshrunken log₂ fold changes  ·  Ordinary tests')

part='05   /   Pathway evidence'
slide('What does a gene signature measure?',
 lead('A signature is a list of genes associated with a biological process. We asked whether genes on each list tended to change together.')+
 terms(['Hypoxia','Genes associated with responses to low oxygen. The study did not measure oxygen levels.'],
 ['Glycolysis','Genes associated with the use of glucose. RNA alone cannot tell us how fast the cells break it down.'],
 ['Inflammation','Genes involved in inflammatory responses. A coordinated change can coexist with different behaviour among individual genes.']),
 'Thesis §2.6  /  Three focal gene lists from the mouse Hallmark collection')
slide('Do related genes move together?',flow(['Rank 16,138 genes','The signed Wald statistic ranks each difference relative to its uncertainty.'],['Match gene sets','49 of 50 mouse Hallmarks have 15–500 members in the rankings.'],['Test enrichment','The fgsea software compares this pattern with one expected by chance (the null distribution).'])+split(big('245 tests')+p('49 sets × five contrasts. Each contrast has its own BH correction.'),sub('Mouse Hallmarks match human gene sets to corresponding mouse genes (orthologues). The pancreas beta-cell set has only 13 eligible members. An additional adjustment across all 245 tests checks sensitivity.'),'equal'),'MSigDB MH 2026.1.Mm  ·  fgsea 1.38.0  ·  Seed 61008  ·  Supplement S2')
const hr=(i,j)=>D.hallmark_focus.find(r=>r.contrast===contrast[i]&&r.pathway===sets[j])
function matrix(){
 let a=''
 names.forEach((s,i)=>a+=txt(287+189*i,27,s,18))
 titles.forEach((n,j)=>{
  a+=txt(177,83+j*72,n,22,'end')
  names.forEach((_,i)=>{
   let r=hr(i,j),v=+r.NES,x=195+189*i,y=43+j*72
   a+=box(x,y,184,66,v<0?'hsl(24,100%,'+(98-13*Math.abs(v))+'%)':'hsl(144,75%,'+(98-15*v)+'%)',n+' · '+names[i]+' · BH-adjusted P '+prob(r.padj)+' · '+r.leadingEdge.split('/').length+' leading genes')
   a+='<g pointer-events="none">'+txt(x+92,y+43,(v>0?'+':'')+fmt(v,3),26,'middle',ink)+'</g>'
  })
 })
 return svg(1156,271,a,'Normalised enrichment scores for three signatures and five contrasts')
}
slide('How to read a pathway score',
 lead('For each comparison, line up genes from the strongest positive evidence to the strongest negative evidence. Where do members of a signature tend to fall?')+
 split(svg(505,202,line(14,98,488,98,ink,2)+[20,24,35,46,62,71,95,132,167,300,452].map(x=>line(x,49,x,94,teal,4)).join('')+[22,162,209,345,387,410,420,442,463,478,484].map(x=>line(x,102,x,147,rust,4)).join('')+txt(15,28,'Positive score',22,'start')+txt(490,182,'Negative score',22,'end'),'Illustration of gene sets concentrated at opposite ends of a ranking'),
 p('Each tick is a gene in the set. A positive score means members cluster near the positive end. A negative score means they cluster near the negative end.')+
 sub('The normalised enrichment score (NES) scales this pattern against a chance distribution. A score of two does not mean a twofold change.'),'equal'),
 'Thesis §2.7  /  Illustrative rankings. Each comparison uses its own list.')
slide('Both groups increase inflammatory RNA after LPS',matrix()+p('Read the inflammation row. '+key('#38DA83','Positive')+' scores show a rise after LPS in each genotype. The '+key('#FF922E','negative')+' interaction reflects a relatively weaker response among signature genes in KO.')+sub('All 15 displayed normalised enrichment scores (NES) meet BH-adjusted P < 0.05 within their comparison. Each column has its own ranking. Subtracting the two LPS scores cannot give the interaction score.'),'Thesis Figure 9a  ·  S2 hallmark_all_contrasts.csv  ·  Colour encodes direction and magnitude of NES')
function curve(i,j){
 const r=hr(i,j),a=D.curves[r.contrast+r.pathway],X=x=>64+x/16138*585,Y=y=>133-y*280
 let s=''
 for(let v of [.2,0,-.2,-.4,-.6,-.8])s+=line(64,Y(v),649,Y(v),v?grey:ink)+txt(52,Y(v)+5,fmt(v,1),15,'end')
 s+=txt(64,24,'Running enrichment score',18,'start')
 for(let k=1;k<a.length-1;k+=2)s+=line(X(a[k][0]),40,X(a[k][0]),55,ink)
 s+='<polyline fill="none" stroke="'+[purple,teal,'#C32A80'][j]+'" stroke-width="4" points="'+a.map(([x,y])=>X(x)+','+Y(y)).join(' ')+'"/>'
 let [x,y]=a.reduce((p,q)=>p[1]<q[1]?p:q)
 s+=dot(X(x),Y(y),6,rust,'Trough at rank '+int(x)+' · score '+fmt(y,3))
 for(let v of [1,4000,8000,12000,16138])s+=txt(X(v),393,int(v),16)
 return svg(687,440,s+txt(350,429,'Rank by signed Wald statistic   →'),'Running enrichment and gene positions')
}
slide('How can inflammation rise in both groups?',
 split(table(['Inflammatory signature','NES'],[['LPS response in WT','+2.358'],['LPS response in KO','+2.372'],['KO vs WT after LPS','−1.465'],['Interaction','−1.656']]),
 p('The first two rows ask what happens after LPS within each group. Both groups mount an inflammatory RNA response.')+
 p('The last row asks which genes respond differently. A subset of inflammatory genes shows weaker relative induction in KO.')+
 sub('The interaction ranks gene-by-gene differences in response. Subtracting the first two scores would answer the wrong question.'),'equal'),
 'Thesis Table 4 and Figure 9a  /  The genotype difference at baseline has NES +1.522.')
slide('Inflammation and MYC targets switch directions',
 table(['Hallmark signature','KO vs WT at rest','KO vs WT after LPS','Interaction'],[
 ['Inflammatory response','+1.52','−1.47','−1.66'],
 ['MYC targets V1','−1.72','+2.26','+2.81'],
 ['MYC targets V2','−1.54','+2.33','+2.76'],
 ['Oxidative phosphorylation','+1.12','+2.36','+2.56'],
 ['TNF signalling via NF-κB','−1.52','−2.35','−2.42']])+
 rule('After LPS, MYC targets rank higher in KO while inflammatory genes rank lower. Ribosome biogenesis also leads the Gene Ontology results for positive interactions.')+
 sub('Each column gives normalised enrichment scores from a separate ranking. Positive scores favour KO or a more positive response in KO.'),
 'Thesis Figure 9b and Table 7  ·  S2 Hallmark results and S5 GO summaries')
slide('Where do signature genes fall in the ranking?',split('<div id="curve"></div>',div(select('pathway','Set',titles),'ctrl')+div(select('comparison','Contrast',[names[4],names[1]]),'ctrl')+'<div id="curveText"></div>'+sub('Ticks locate members in the ranking. The red dot marks the lowest point. The members to its right form the negative leading edge, the genes that account for much of this pattern.')),'Thesis Figures 10–12  ·  Ranked from largest to smallest statistic  ·  The running score is unnormalised')
function drawCurve(){
 const i=$('comparison').selectedIndex?1:4,j=$('pathway').selectedIndex,r=hr(i,j)
 $('curve').innerHTML=curve(i,j)
 $('curveText').innerHTML=tag('h3',titles[j]+' · '+names[i])+p('NES '+fmt(r.NES,3)+'<br>BH-adjusted P = '+prob(r.padj)+'<br>'+r.leadingEdge.split('/').length+' leading genes of '+r.size)+(r.pvalue_at_eps_floor==='TRUE'?p('Raw P reached the method’s lower limit of 10⁻¹⁰.'):'')
}
$('comparison').onchange=$('pathway').onchange=drawCurve
drawCurve()
slide('Many of the same genes link hypoxia and glycolysis',split(table(['Hypoxia and glycolysis','Shared','Union','Jaccard'],[['Full gene sets',65,334,'0.195'],['In the ranking',53,276,'0.192'],['Leading genes after LPS',25,91,'0.275'],['Leading genes in interaction',27,94,'0.287']])+rule('The Jaccard score is the fraction shared. Count each gene once across both lists (the union), then divide the shared count by that total.'),big('27 of 94')+p('distinct leading genes in the interaction contribute to both signatures.')+sub('Inflammation shares only three of its leading interaction genes with hypoxia and one with glycolysis. The two metabolic signals rely partly on the same evidence.')),'Thesis Figure 13  ·  S3 pathway_overlap.tsv  ·  Counts refer to distinct genes at each level')
function forest(){
 let a=''
 for(let i=-5;i<=1;i++)a+=line(102+(i+5)*79,10,102+(i+5)*79,353,i===0?ink:grey)+txt(102+(i+5)*79,379,i)
 ;['Pdk1','Tpi1','Pgk1','Ldha','Slc16a3','Ero1a','P4ha1'].forEach((g,i)=>{
  let r=D.driver_effects.find(r=>r.contrast==='interaction'&&r.gene===g),x=v=>102+(5+Number(v))*79,y=33+i*49
  a+=txt(88,y+6,g,19,'end')+line(x(r.Wald_lower_95),y,x(r.Wald_upper_95),y,teal,3)+dot(x(r.log2FoldChange),y,6,teal,g+' · '+fmt(r.Wald_lower_95)+' to '+fmt(r.Wald_upper_95))+txt(618,y+6,fmt(r.log2FoldChange),18,'end')
 })
 return svg(637,425,a+txt(340,414,'Interaction (log₂ units)'),'Metabolic genes and nominal 95% Wald intervals')
}
const focusKeys=['set_hypoxia','set_glycolysis','set_inflammatory_response']
const stories=[
 'Pdk1 fell in KO and rose in WT. Tpi1 rose in both groups, with a smaller increase in KO.',
 'Five highlighted genes also appear in the hypoxia selection. Slc16a3 rose more strongly in WT than in KO.',
 'Cxcl5 and Ccrl2 both lie left of zero. The difference for Ccrl2 was already apparent before stimulation.'
]

slide('Which genes stand out after stimulation?',
 div('<div class="triptych">'+focusKeys.map((k,i)=>panel('volcano_'+k,titles[i])).join('')+'</div>')+
 sub('Each outline identifies six selected genes. Points farther left have lower expression in KO after LPS. Higher points have smaller Wald P values. The next slide keeps the horizontal axis and uses height to show the change from baseline.'),
 'Thesis Figures 14a, 15a and 16a  ·  Vertical scales vary by signature')
slide('How far did the gap change after LPS?',div(split('<div id="setPanel"></div>',div(select('focusSet','Signature',titles),'ctrl')+'<p id="setStory" aria-live="polite"></p>'+sub('Each point is a ranked signature member. Left of zero means lower expression in KO after LPS. Height shows the interaction in log₂ units. Vertical ranges vary by set.')),'live')+div('<div class="triptych">'+focusKeys.map((k,i)=>panel(k,titles[i])).join('')+'</div>'+sub('Coloured points mark six leading-edge examples per set. The horizontal axis compares KO with WT after LPS. Height shows the interaction.'),'srprint'),'Thesis Figures 14d, 15d and 16d  ·  S3 pathway_driver_selection.tsv  ·  Selection uses both focal contrasts')
function focusPanel(){
 const i=$('focusSet').selectedIndex
 $('setPanel').innerHTML=panel(focusKeys[i],titles[i])
 $('setStory').textContent=stories[i]
}
$('focusSet').onchange=focusPanel
focusPanel()
slide('Which genes contribute to the metabolic pattern?',split(forest(),p('<em>Tpi1</em>, <em>Pgk1</em>, <em>Ldha</em>, <em>Ero1a</em> and <em>P4ha1</em> appear in both six-gene panels.')+p('<em>Pdk1</em> appears in the hypoxia selection and <em>Slc16a3</em> in the glycolysis selection.')+sub('The lines show nominal 95% Wald intervals for selected genes. Each panel takes the six largest absolute Wald statistics across the LPS genotype and interaction comparisons.')),'Thesis Figures 14b and 15b  ·  Source S3 driver_effects.tsv  ·  Estimates show transcriptional changes, not metabolic flux')
slide('A similar gap can arise in different ways',
 split(geneLines('Pdk1')+p('<em>Pdk1</em> rose in WT (+1.07) and fell in KO (−2.91). At rest each library had 1,236–2,430 reads.'),
 geneLines('Slc16a3')+p('<em>Slc16a3</em> rose in both groups, by 3.62 in WT and 0.54 in KO. Its resting level was already lower in KO.'),'equal')+
 sub('After LPS the KO differences were almost identical (−4.40 and −4.37 log₂ units). The slopes explain how the cultures reached those levels.'),
 'Thesis Figures 14b–d and 15b–d  ·  Table 5  ·  Log₂ expression relative to WT control')
slide('Why do 278 genes appear in 814 records?',flow(['814 records','Each entry links one gene, one signature and one contrast.'],['278 distinct genes','Each gene has a rank in five contrasts and twelve normalised counts.'],['13 displayed genes','Overlapping selections give seven metabolic and six inflammatory examples.'])+rule(table(['Supplement S3','Match by','Evidence'],[['pathway_driver_complete.tsv','Gene, set, contrast','Effect and uncertainty'],['driver_ranks.tsv','Gene, contrast','1,390 rank positions'],['all_driver_normalised_counts.tsv','Gene','3,336 observations']])),'Thesis §2.7  ·  Supplement S3  ·  The selection illustrates a statistical contribution without assigning causality')
part='06   /   Sensitivity and limits'
function go(){
 let a=''
 D.GO_display.slice(0,7).forEach((r,i)=>{
  let y=22+i*52,w=r.Count*2.65
  a+=txt(6,y,r.Description,17,'start')+box(6,y+8,w,13,'hsl('+(18+i*41)+',82%,42%)',r.ID+' · '+r.Count+' genes')+txt(w+16,y+19,r.Count,16,'start')
 })
 return svg(520,371,a,'Number of lower-expression genes annotated to each of the seven highest-ranked terms')
}
slide('Which biological processes appear unusually often?',
 lead('Gene Ontology (GO) links genes to biological processes. Each link is an annotation. A single gene can have several annotations.')+
 flow(['Choose genes','Start with genes that have less RNA in KO than WT after LPS.'],['Define the comparison pool','Include genes that could have entered this list and have a matching annotation.'],['Count overlaps','Ask whether more genes carry a given annotation than expected by chance.'])+
 rule('This test counts members of a selected list. The earlier Hallmark analysis instead used the position of genes across a complete ranking.'),
 'Thesis §2.6  /  The hypergeometric test compares the observed overlap with a random selection of the same size.')
slide('Lower expression under LPS spans multiple processes',split(go(),p('Of 2,950 genes with lower RNA in KO, 2,244 had matching annotations. The comparison pool contained 12,718 genes.')+big('437 of 5,517')+p('eligible Gene Ontology biological processes met BH-adjusted P < 0.05.')+sub('Bars count selected genes in each term, ordered by adjusted P. The angiogenesis annotation does not demonstrate blood-vessel formation in these cultures.'),'equal'),'Thesis Figure 18  ·  Seven leading terms  ·  Hypergeometric overrepresentation  ·  Terms can share genes')
slide('The choice of background changes the result',p('Keep the same 130 genes with lower expression. Change the annotation source, the pool of comparison genes or the set of terms tested. How many processes pass the cutoff?')+table(['Analysis policy','Gene pool','Matched genes','Terms tested','Passed cutoff'],[['Earlier annotation, default universe','29,008',117,'2,758',524],['Earlier annotation, tested genes','14,046',117,'2,767',283],['Updated annotation, overlaps only','13,347',115,'2,667',295],['Updated annotation, all eligible terms','13,347',115,'5,598',207]])+rule('Including eligible terms with zero overlap increases the number of tests. This sensitivity analysis uses a smaller input list than the 2,950-gene analysis.'),'Thesis Table 6  ·  history/controlled_GO.tsv  ·  Fixed list from the earlier effect-threshold test')
slide('Changing the test shifts the count from 179 to 191',split(table(['KO vs WT after LPS','Genes'],[['Earlier test, six genes omitted',179],['Earlier test, genes restored',179],['Factorial fit, greaterAbs2014',179],['Factorial fit, greaterAbs',191]]),p('Restoring the six missing rows preserved the earlier discovery list. Changing the threshold test on a fixed fit changed the total.')+sub('Modelling four groups separately or using genotype and treatment gives the same main lists. The full results handle eight genes differently because both LPS groups have zero counts for them.'),'equal')+rule('To compare software versions fairly, keep the question, the genes and the fitted model fixed.'),'Thesis §3.8  ·  history/threshold_bridge.tsv and history/sensitivity_summary.tsv')
slide('What else could explain the differences?',table(['Source of uncertainty','Evidence','Consequence'],[['Read processing','Two WT controls differ in apparent trimming. KO mapping rates are lower.','Technical differences could contribute to the genotype contrast.'],['Strand orientation','In six LPS libraries, 97.02–99.28% of informative sampled reads ran opposite to the gene. We counted both strands.','Changing the counting method in the LPS arm alone would confound counting mode and treatment.'],['Donor identity','Three libraries per group and no verified cross-treatment pairing.','Shared donors could alter uncertainty. One time point cannot show how fast cells respond.']],'prose')+rule('Recounting every sample the same way and confirming which samples came from each mouse would address the main technical uncertainties.'),'Thesis §5  ·  S1 processing.tsv  ·  S2 strand_orientation.tsv')
slide('How much did strand assignment matter?',
 split(big('0.982')+p('Spearman correlation between the genotype differences estimated by the two counting methods across 13,229 genes.'),
 p('For <em>Pdk1</em>, <em>Slc16a3</em>, <em>Cxcl5</em>, <em>Ccrl2</em> and <em>Hif1a</em>, each estimate moved by less than 0.04 log₂ units.')+
 rule('For <em>Lars2</em>, the difference fell from +5.32 to +0.16. For <em>Ankrd37</em>, it grew from −4.90 to −6.63.'),'equal')+
 sub('Only the six stimulated libraries had archived alignments. This comparison addresses expression after LPS. Estimating the interaction also requires resting cultures.'),
 'Thesis §3.9  ·  S5  ·  Unstranded and reverse-stranded counts from the same alignments')
slide('Strand choice can change a single gene count',
 split(table(['Pilot measurement','WT control 1','KO LPS 1'],[
 ['Mapped reads','89.23%','86.88%'],
 ['Unstranded correlation','0.9949','0.9945'],
 ['<em>Lars2</em> unstranded','4,024','230,864'],
 ['<em>Lars2</em> reverse','417','407']])+
 sub('Correlation compares historical and new unstranded log₂(count + 1) values across 40,840 genes. Mapping rates use trimmed reads.'),
 p('Both libraries ran locally. Counts agreed closely overall when both pipelines ignored strand.')+
 rule('On the same KO alignment, reverse counting assigned only 407 reads to <em>Lars2</em>. Agreement across genes can hide a large change at one locus.')+
 sub('These samples differ in genotype and treatment. They cannot estimate an interaction.'),'equal'),
 'Companion S6  ·  Two-library Subjunc pilot  ·  The twelve-library model retains the historical counts')
slide('The KO transcript often skips exon 2',
 split(table(['LPS library','Exon 2 depth','Exon 1 → 3 reads'],[
 ['WT 1','830.13','0'],['WT 2','812.55','0'],['WT 3','943.48','0'],
 ['KO 1','0.92','617'],['KO 2','2.10','634'],['KO 3','1.28','826']]),
 p('Total <em>Hif1a</em> RNA was higher in KO after LPS. Yet exon 2 had very little coverage in all three KO libraries.')+
 rule('Reads joined exon 1 directly to exon 3 in every KO library. None did so in WT. This supports exon skipping even though a few KO reads still included exon 2.')+
 sub('Only the six archived LPS alignments contribute here. RNA coverage cannot establish protein function.'),'equal'),
 'Thesis Figure 19 and Table 8  ·  NM_010431.2  ·  Mean depth per base and junction reads  ·  S5')
slide('What would establish a functional change?',flow(['Metabolism','Compare transcriptional changes with direct metabolic measurements in matched cultures.'],['Inflammation','Compare chemokine RNA with secreted protein across genotypes and time points.'],['HIF-1α function','Measure the protein and confirm the targeted transcript region independently.'])+rule('The <em>Hif1a</em> example shows why the distinction matters. Gene-level RNA was higher in KO under LPS by 0.975 log₂ units, even as coverage of exon 2 fell.'),'Thesis Table 5 and §§4.5, 5.5  ·  Proposed follow-up questions  ·  Current measurements are bulk RNA')

slide('What would distinguish timing from magnitude?',flow(['Recount the reads','Check strand orientation and process all twelve libraries consistently. Trace changes in the fitted interactions.'],['Follow each donor','Measure baseline, early activation and the 18-hour response in matched cultures. Compare when the genotypes diverge.'],['Link RNA to function','Pair Cxcl5 expression with released CXCL5 and the metabolic signatures with measured glycolytic flux.'])+rule('A difference that closes over time would favour a delay. A persistent gap would support a sustained difference in induction.'),'Thesis §§5.4–5.5  ·  Proposed follow-up studies')
part='07   /   Reviewing the project'
slide('Who generated the data and the analysis?',flow(['Public study','The GSE131364 investigators generated the mouse macrophage libraries and deposited the reads.'],['MSc project','Debaditya Chatterjee processed and analysed the reads for his 2022 Birmingham MSc dissertation under Professors Andrew Clark and Jean-Baptiste Cazier.'],['2026 analysis','The work presented here adds sample reconciliation, factorial tests, sensitivity checks, ranked enrichment and gene-level interpretation.'])+rule('Codex assisted with code, validation, writing and visual presentation. The repository includes the inputs, assumptions, numerical checks and known limitations for independent review.'),'Author and scope  ·  README.md  ·  S4 comparison_checks.tsv  ·  Original work © Debaditya Chatterjee. All rights reserved.')
slide('How the model accounts for sample differences',
 terms(['Library size','DESeq2 uses size factors to adjust for sequencing depth and differences in the mix of RNA across libraries. WT and control are the reference levels.'],
 ['Variable counts','A negative-binomial model allows counts to vary between samples. A parametric dispersion trend estimates how this variation depends on average expression.'],
 ['Estimates and tests','Wald tests compare unshrunken estimates with their uncertainty. For ranking and display, shrinkage pulls less precise estimates towards zero.'])+
 rule('The model uses integer counts. The sample plots use normalised counts so the same gene can be compared across libraries.'),
 'Technical methods  /  Thesis §2.4  /  DESeq2 1.52.0  /  config/modern-analysis.json')
slide('How can a reviewer check a result?',table(['Question','Where to look','What to check'],[['Which sample?','metadata/ and data/','Run accessions and integer counts'],['Which test?','config/ and scripts/modern_fit.R','Contrast, filter, effect threshold and BH family'],['Which genes?','expected/model/','Ordinary and threshold results by gene'],['Which pathways?','resources/ and expected/','Gene sets, rankings and full result families'],['Benchmark display?','evidence.tsv and manuscript/edition/','Generator, input files and displayed values'],['Which prior checks?','history/ and tests/','Sensitivity summaries and driver checks']],'dense prose')+rule('For <em>Cxcl5</em>, start at Figure 16. Match the sample and effect tables by gene name. Compare the interaction estimate with the ordinary model table.'),'Repository guide  ·  See WORKFLOWS.md for environment, pipeline and output paths')
slide('Two routes reproduce the benchmark edition',flow(['Frozen displays','Manuscript, approved cover, 27 scientific panels and seven tables'],['Document build','Quarto creates the Word file. LibreOffice refreshes fields and exports the PDF.'],['Verification','Check prose against the author edition and graphics against source. Page breaks may differ from Word.'])+flow(['Full analysis','40,840 rows of integer counts and twelve library identities'],['Statistical build','Filter counts, fit DESeq2, test Hallmark and GO sets, regenerate the displays.'],['Verification','Compare result tables and PNGs, then run the document checks above.'])+sub('Both routes target the 75-page benchmark. The 84-page final thesis, its S5 tables and the S6 pilot are separate evidence supplied alongside it.'),'reproduce.py  ·  Frozen output in work/frozen  ·  Analysis output in work/full')
slide('Running a local verification',split('<h3>From a clean checkout</h3><code>python -B audit.py<br>python -B install.py<br><br>$py = ".&#92;.venv&#92;Scripts&#92;python.exe"<br>&amp; $py -B reproduce.py frozen<br>&amp; $py -B reproduce.py full</code>'+rule('For the document route alone, use <code>install.py --render-only</code> and run the frozen command.'),p('Windows x64, CPython 3.12.14, 7-Zip and Times New Roman are required.')+p('The installer checks pinned downloads. Leave extra files outside the checkout or in the work directory.')+sub('GitHub Actions checks the slide and supplement builds on each push. A manual run also tests both thesis routes on Windows Server 2022.'),'equal'),'Authorised use only  ·  WORKFLOWS.md  ·  PowerShell  ·  All rights reserved for original materials')
slide('Data, methods and further reading',table(['Source','Role in this study'],[['GEO GSE131364','Macrophage RNA sequencing and sample metadata'],['Dobin et al. (2013) and Liao et al. (2014)','Read alignment and gene assignment'],['Love et al. (2014) and Stephens (2017)','DESeq2 and adaptive shrinkage'],['Subramanian et al. (2005) and Liberzon et al. (2015)','Ranked enrichment and Hallmark signatures'],['MSigDB MH 2026.1.Mm','Mouse orthologues of Hallmark gene sets'],['Gene Ontology and org.Mm.eg.db 3.23.0','Biological process membership and annotation']],'dense prose')+rule('The thesis bibliography links to the literature. The supplement contains sample records, model results, signature membership and the comparison ledger.'),'Thesis references and S1–S5  ·  Pilot note S6  ·  See third-party notices for resource terms')
part='08   /   Conclusion'
slide('The response to LPS varies by Hif1a genotype',split(div('Both groups increase inflammatory RNA after LPS. The magnitude of induction depends on the gene.','eq')+rule('<em>Cxcl5</em> responds less strongly in KO. For <em>Ccrl2</em>, the difference is already present before stimulation.'),big('3,926')+p('genes show evidence of a different response at BH-adjusted P below 0.05.')+p('Many of the same genes contribute to the weaker hypoxia and glycolysis responses in KO. Following each group from rest reveals where the responses diverge.'),'equal'),'Debaditya Chatterjee  ·  GSE131364  ·  © 2026. All rights reserved.','dark')
const sections=Array.from(document.querySelectorAll('section'))
$('jump').innerHTML=titleList.map((s,i)=>tag('option',(i+1)+' / '+titleList.length+'   '+s)).join('')
let index=0
function show(i){
 index=Math.min(sections.length-1,Math.max(0,Number.isInteger(i)?i:0))
 sections.forEach((el,j)=>el.classList.toggle('active',j===index))
 $('jump').selectedIndex=index
 $('prev').disabled=index===0
 $('next').disabled=index===sections.length-1
 $('hint').style.display='none'
 history.replaceState(null,'','#'+(index+1))
}
function fit(){
 const scale=Math.min(innerWidth/1280,(innerHeight-55)/720)
 stage.style.transform='translate('+((innerWidth-1280*scale)/2)+'px,'+((innerHeight-55-720*scale)/2)+'px) scale('+scale+')'
}
onresize=fit
$('jump').onchange=e=>{show(e.target.selectedIndex);e.target.blur()}
$('next').onclick=()=>show(index+1)
$('prev').onclick=()=>show(index-1)
$('expand').onclick=()=>document.fullscreenElement?document.exitFullscreen():document.documentElement.requestFullscreen?.()
addEventListener('keydown',e=>{
 if(e.target.matches('input,select'))return
 if(['ArrowRight','PageDown'].includes(e.key))show(index+1)
 if(['ArrowLeft','PageUp'].includes(e.key))show(index-1)
 if(e.key==='Home')show(0)
 if(e.key==='End')show(sections.length-1)
})
function tooltip(e){
 const t=e.target.dataset?.tip,h=$('hint')
 if(!t){h.style.display='none';return}
 const r=e.target.getBoundingClientRect()
 h.textContent=t;h.style.display='block'
 h.style.top=Math.max(0,Math.min(innerHeight-h.offsetHeight-4,r.bottom+6))+'px'
 h.style.left=Math.max(0,Math.min(innerWidth-h.offsetWidth-4,r.left))+'px'
}
stage.onpointerover=tooltip
stage.addEventListener('focusin',tooltip)
stage.onpointerleave=()=>$('hint').style.display='none'
stage.addEventListener('focusout',stage.onpointerleave)
let start
stage.ontouchstart=e=>{start=e.target.matches('input,select')?null:e.touches[0].clientX}
stage.ontouchend=e=>{if(start==null)return;let dx=e.changedTouches[0].clientX-start;if(Math.abs(dx)>65)show(index-Math.sign(dx))}
function reset(){
 $('focusSet').selectedIndex=0;focusPanel()
 for(let id of ['test','gene','which','pathway','comparison'])$(id).selectedIndex=0
 $('cut').value=50;bars();cloud();samples();drawCurve()
}
addEventListener('beforeprint',reset)
if(location.protocol==='file:'){
 const link=document.querySelector('nav a')
 link.textContent='Open PDF'
 link.removeAttribute('download')
 link.target='_blank'
 link.rel='noopener'
}
fit()
show(Number(location.hash.slice(1))-1)
