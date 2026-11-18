(* ::Package:: *)

(* ::Title:: *)
(*MaxQuant protein-group consolidation*)


(* ::Subtitle:: *)
(*Annotates MaxQuant proteinGroups output and consolidates protein groups that share peptide evidence*)


(* ::Text:: *)
(*Version 1.0.0 [release date]. Barr-Gillespie laboratory, Oregon Health & Science University. Method: Krey et al. (2017) Methods Enzymol. 585, doi:10.1016/bs.mie.2016.09.023. See README.md for the full description, inputs, and outputs.*)


(* ::Text:: *)
(*How to use: (1) put the MaxQuant proteinGroups.txt file in the input folder and the reference tables in the reference folder; (2) set the user entries below; (3) evaluate the notebook (Evaluation > Evaluate Notebook). Steps 1-9 write four CSV files to the input folder. Step 10 is optional.*)


(* ::Section:: *)
(*User entries*)


(* ::Text:: *)
(*inputname is the MaxQuant file name (.txt or .xls). sharedpeptidepercentage is the percentage of shared evidence (intersection over union of MaxQuant evidence IDs) above which two protein groups are merged into one family; 20 was used for the epiphycan / tectorial membrane study. basedirectory holds the input file and receives the output files; referencedirectory holds the species abbreviation, contaminant, and Ensembl tables. By default both are set relative to this notebook (repository layout: notebook/, reference/, example/input/). This version keeps reversed (decoy) entries in the output.*)


inputname="proteinGroups 2014 TM pilot 2026-11-18a.txt"; (* MaxQuant proteinGroups file; set to the example file *)
sharedpeptidepercentage=20; (* % shared evidence that forces two groups together *)

notebookdirectory=Quiet[Check[NotebookDirectory[],Directory[]]];
basedirectory=FileNameJoin[{notebookdirectory,"..","example","input"}]<>$PathnameSeparator; (* input and output folder *)
referencedirectory=FileNameJoin[{notebookdirectory,"..","reference"}]<>$PathnameSeparator; (* reference tables *)


(* ::Section:: *)
(*1. Read the MaxQuant file*)


(* ::Text:: *)
(*Imports proteinGroups, then takes the MaxQuant id, Protein IDs, Majority protein IDs, Evidence IDs, and molecular mass (converted from kDa to Da) by column name.*)


starttime=AbsoluteTime[]; (* start of the run-time report printed at the end of step 9 *)
originalname=inputname;
SetDirectory[basedirectory];
input=Import[basedirectory<>inputname, "TSV"];
inputlength=Length[input];
inputname=StringDrop[inputname,-4];

allcapsfirstline=ToUpperCase[input[[1]]];

(* Column 1 - id *)
column1position=Position[allcapsfirstline,"ID"][[1]][[1]];
output=input[[All,column1position]];
output[[1]]="MaxQuant ID";
outputlength=Length[output];

(* Columns 2-3 - Protein IDs, Majority protein IDs, Molecular mass *)
column2position=Position[allcapsfirstline,"PROTEIN IDS"][[1]][[1]];
column3position=Position[allcapsfirstline,"MAJORITY PROTEIN IDS"][[1]][[1]];

(* Column 4 - Evidence IDs *)
column4position=Position[allcapsfirstline,"EVIDENCE IDS"][[1]][[1]];

(* Column 5 - Molecular mass *)
column5position=Position[allcapsfirstline,"MOL. WEIGHT [KDA]"][[1]][[1]];
output=Transpose[{output,input[[All,column2position]],input[[All,column3position]],input[[All,column4position]],1000*input[[All,column5position]]}];
output[[1,5]]="Molecular mass";


(* ::Section:: *)
(*2. Best protein, species, description, and symbol*)


(* ::Text:: *)
(*The best protein is the first of the Majority protein IDs. The species is detected from the Ensembl prefix, and the matching abbreviation and contaminant tables are loaded from the reference folder. Description and symbol of the best protein come from the abbreviation table ("None" if absent); reversed entries are labeled REVERSED.*)


(* Column 6 - Best protein *)
output[[1]]=Append[output[[1]],"Best protein identifier"];
For[
i=2,
i<outputlength+1,
i++,
(* The best protein is the first identifier in "Majority protein IDs" *)
majorityproteinids=StringSplit[output[[i,3]],";"];
If[
Length[majorityproteinids]>0,
output[[i]]=Append[output[[i]],majorityproteinids[[1]]];
]
];

(* Species is set when more than half of the best-protein identifiers have the Ensembl prefix for chicken, human, or mouse *)
(* Determine species *)
idlength=Length[StringTake[output[[All,6]],7]]; (* Length of list of identifiers *)
Which[
Length[Position[StringTake[output[[All,6]],7],"ENSGALP"]]/idlength>0.5,
species="chick";Print["Species = "<>species],
Length[Position[StringTake[output[[All,6]],7],"ENSP000"]]/idlength>0.5,
species="human";Print["Species = "<>species],
Length[Position[StringTake[output[[All,6]],7],"ENSMUSP"]]/idlength>0.5,
species="mouse";Print["Species = "<>species],
True,
Print["Need to add species to list"]
];

abbrv=Import[referencedirectory<>"_1_"<>species<>"_abbreviations.csv", "CSV"];
abbrv=Union[abbrv];
abbrvlength=Length[abbrv];

contam=Import[referencedirectory<>"_2_"<>species<>"_contaminants.csv", "CSV"];
contam=Union[contam];
contamlength=Length[contam];



(* Columns 7-8 - Best protein description, Best protein symbol *)
output[[1]]=Flatten[Append[output[[1]],{"Best protein description","Best protein symbol"}]];
Print["Finding descriptions & symbols"];
Monitor[
For[
i=2,
i<outputlength+1,
i++,
output[[i]]=Flatten[Append[output[[i]],{"None","None"}]];
If[ (* Is the identifier in the abbreviation table? *)
Position[abbrv[[All,1]],output[[i,6]]]!={},
lineposition=Position[abbrv[[All,1]],output[[i,6]]][[1]][[1]];
output[[i,7]]=abbrv[[lineposition,2]];
output[[i,8]]=abbrv[[lineposition,3]]
];
If[ (* Is it a reversed entry? *)
StringTake[output[[i,6]],3]=="REV",
output[[i,7]]="REVERSED";
output[[i,8]]=output[[i,6]]
]
],
ProgressIndicator[i/outputlength]
];


(* ::Section:: *)
(*3. Peptide and iBAQ columns*)


(* ::Text:: *)
(*Appends every "Unique peptides ..." column and every column beginning "iBAQ" (iBAQ peptides, iBAQ, and iBAQ per experiment).*)


(* Peptide columns *)
spectralcountcolumns={};
inputwidth=Length[input[[1]]];
For[
k=1,
k<inputwidth+1,
k++,
If[
StringMatchQ[input[[1,k]],"Unique peptides *"],(* Used to say "Experiments" *)
spectralcountcolumns=Append[spectralcountcolumns,k]
]
];
spectralcountcolumnslength=Length[spectralcountcolumns];
For[
i=1,
i<outputlength+1,
i++,
For[
m=1,
m<spectralcountcolumnslength+1,
m++,
output[[i]]=Append[output[[i]],input[[i,spectralcountcolumns[[m]]]]]
]
];

(* iBAQ columns*)
iBAQcolumns={};
For[
k=1,
k<inputwidth+1,
k++,
If[
StringMatchQ[input[[1,k]],"iBAQ*"],
iBAQcolumns=Append[iBAQcolumns,k]
]
];
iBAQcolumnslength=Length[iBAQcolumns];
For[
i=1,
i<outputlength+1,
i++,
For[
m=1,
m<iBAQcolumnslength+1,
m++,
output[[i]]=Append[output[[i]],input[[i,iBAQcolumns[[m]]]]]
]
];


(* ::Section:: *)
(*4. Sort by iBAQ and remove contaminants*)


(* ::Text:: *)
(*Sorts rows by total iBAQ, highest first, so that the most abundant member of any family comes first. Removes contaminant groups; reversed entries are kept and removed downstream.*)


(* Remove contaminants & reversed *)

(* Rows are sorted by total iBAQ (column "iBAQ"), highest first *)
sortoncolumn=Position[output[[1]],"iBAQ"][[1]][[1]];
firstline=output[[1]]; (* saves first line for later *)

nofirstline=Rest[output]; (* drops first line to allow simple sorting *)
nofirstlinelength=Length[nofirstline];

newoutput={};
order=Reverse[Ordering[nofirstline[[All,sortoncolumn]]]];
orderlength=Length[order];

Print["Ordering table"];
Monitor[
For[
i=1,
i<orderlength+1,
i++,
For[
j=1,
j<nofirstlinelength+1,
j++,
If[
order[[i]]-1==nofirstline[[j,1]], (* it's minus one because MaxQuant starts with "0" *)
newoutput=Append[newoutput,nofirstline[[j]]]
]
]
],
ProgressIndicator[i/orderlength]
]

newoutput=Prepend[newoutput,firstline];
newoutputlength=Length[newoutput];

(* Groups whose best protein is in the contaminant table, or starts with "CON", are removed; reversed (REV) entries are kept *)
contam=Flatten[contam];

bestproteinposition=Position[newoutput[[1]],"Best protein identifier"][[1]][[1]];
For[
i=newoutputlength,
i>0,
i--,
If[
MemberQ[contam,newoutput[[i,bestproteinposition]]]||
StringTake[newoutput[[i,bestproteinposition]],3]=="CON"
(* DON'T DROP REVERSED
||
StringTake[newoutput[[i,bestproteinposition]],3]=="REV"
*),
newoutput=Drop[newoutput,{i}]
]
]


(* ::Section:: *)
(*5. Symbols for all proteins in each group*)


(* ::Text:: *)
(*Looks up the symbol of every identifier in Protein IDs and lists the unique symbols in a new "Protein symbols" column. Identifiers without a symbol are collected for the _0_SYMBOLS_TO_ADD.csv file.*)


(* Finding symbols for all matching entries *)

inputlength=Length[input];

newoutputlength=Length[newoutput];
newcolumn=Table["None",{newoutputlength}];
new2output=Transpose[Insert[Transpose[newoutput],newcolumn,{3}]];

new2output[[1,3]]="Protein symbols";
new2outputlength=Length[new2output];

symbolstoadd={};
Print["Finding symbols"];
Monitor[
For[
i=2,
i<new2outputlength+1,
i++,
grouplinelength=Length[new2output[[i,2]]];
grouplineidentifiers=StringSplit[new2output[[i,2]],";"];
(* find symbols for all *)
grouplineidentifierslength=Length[grouplineidentifiers];
grouplinesymbols={};
For[
k=1,
k<grouplineidentifierslength+1,
k++,
Which[
Position[abbrv[[All,1]],grouplineidentifiers[[k]]]!={},
grouplinesymbols=Append[grouplinesymbols,abbrv[[Position[abbrv[[All,1]],grouplineidentifiers[[k]]][[1]][[1]],3]]],
(* else *)
StringTake[grouplineidentifiers[[k]],3]=="REV",
grouplinesymbols=Append[grouplinesymbols,grouplineidentifiers[[k]]],
(* else *)
True,
grouplinesymbols=Append[grouplinesymbols,grouplineidentifiers[[k]]];
symbolstoadd=Append[symbolstoadd,{grouplineidentifiers[[k]],"None","None"}]
]
];
(* Identifiers not in the abbreviation table keep their identifier as "symbol" and are listed in symbolstoadd *)
grouplinesymbols=Union[grouplinesymbols]; 
new2output[[i,3]]=StringReplace[ToString[grouplinesymbols],{"{"->"",", "->";","}"->""}];
],
ProgressIndicator[i/new2outputlength]
];


(* ::Section:: *)
(*6. Find groups that share evidence*)


(* ::Text:: *)
(*Compares the Evidence IDs (MaxQuant evidence records, i.e., identified peptide features including modified forms) of every pair of groups. Records all groups sharing any evidence, and the groups whose shared fraction exceeds sharedpeptidepercentage. This step scales with the square of the number of groups.*)


(* Finding MaxQuant groups that share peptides *)

new2outputlength=Length[new2output];
newcolumn=Table["None",{new2outputlength}];
neweroutput=Transpose[Insert[Transpose[new2output],newcolumn,{{6},{6}}]];

neweroutput[[1,6]]="Redundant groups sharing any peptides";
neweroutput[[1,7]]="Redundant groups sharing >"<>ToString[sharedpeptidepercentage]<>"% peptides";
neweroutputlength=Length[neweroutput];

Print["Finding peptide groups"];
Monitor[
For[
i=2,
i<neweroutputlength+1,
i++,
shared={};
sharedoverxxpercent={};
 (* neweroutput[[i,5]] is the "evidence" column--modified and unmodified peptides *)
neweroutput[[i,5]]=ToString[neweroutput[[i,5]]]; (* necessary if only a single peptide *)
presentevidencegroup=StringSplit[neweroutput[[i,5]],";"];  (* starting protein entry *)
For[
j=2,
j<neweroutputlength+1,
j++,
neweroutput[[j,5]]=ToString[neweroutput[[j,5]]]; (* necessary if only a single peptide *)
compareevidencegroup=StringSplit[neweroutput[[j,5]],";"];  (* compared to all protein entries *)
If[
Intersection[presentevidencegroup,compareevidencegroup]!={},  (* if peptides are shared *)
shared=Append[shared,neweroutput[[j,1]]]  (* append the group id on to the row *)
];
If[
Intersection[presentevidencegroup,compareevidencegroup]!={}
(* Shared fraction = evidence IDs in common / evidence IDs in either group (intersection over union) *)
&&Length[Intersection[presentevidencegroup,compareevidencegroup]]/Length[Union[presentevidencegroup,compareevidencegroup]]>sharedpeptidepercentage/100,  sharedoverxxpercent=Append[sharedoverxxpercent,neweroutput[[j,1]]]  (* append the group id on to the row *)
];
];
neweroutput[[i,6]]=Union[shared] ; (* add the list of group ids to the last column *)
neweroutput[[i,7]]=Union[sharedoverxxpercent] (* add the list of proteins sharing >xx% peptides to the last column *)
],
ProgressIndicator[i/neweroutputlength]
]


(* ::Section:: *)
(*7. Consolidate families*)


(* ::Text:: *)
(*Keeps groups linked to at least one other group by the threshold criterion, and merges candidate families whose member lists overlap, in order of decreasing iBAQ.*)


(* Consolidating groups *)

groupscolumn1position=1;
groupscolumn2position=Position[neweroutput[[1]],"Best protein symbol"][[1]][[1]];
groupscolumn3position=Position[neweroutput[[1]],"Best protein identifier"][[1]][[1]];
groupscolumn4position=Position[neweroutput[[1]],"Redundant groups sharing >"<>ToString[sharedpeptidepercentage]<>"% peptides"][[1]][[1]];
groupscolumn5position=Position[neweroutput[[1]],"Protein IDs"][[1]][[1]];
groupscolumn6position=Position[neweroutput[[1]],"Protein symbols"][[1]][[1]];
groups=Transpose[{neweroutput[[All,1]],neweroutput[[All,groupscolumn2position]],neweroutput[[All,groupscolumn3position]],neweroutput[[All,groupscolumn4position]],neweroutput[[All,groupscolumn5position]],neweroutput[[All,groupscolumn6position]]}];
groups=Rest[groups];
grouplength=Length[groups];
(* groups now has all entries with the best protein id number, abbreviation, proteins sharing peptides (if any), all protein IDs, and all protein symbols *)

For[ (* Trims table by removing all single protein entries and contaminants *)
i=grouplength,
i>0,
i--,
If[
Length[groups[[i,4]]]==1||groups[[i,2]]=="CONTAM",
groups=Drop[groups,{i,i}]
];
]

(* Goes through all entries (redundant groups) *)
grouplength=Length[groups];
Print["Consolidating groups"];
Monitor[
For[ 
i=1,
i<grouplength+1,
i++,
For[ (* and compares them to all entries not yet analyzed, consolidating them into full groups *)
j=i+1,
j<grouplength+1,
j++,
If[
(* Two candidate families are merged if their lists of linked MaxQuant groups overlap *)
Intersection[groups[[i,4]],groups[[j,4]]]!={},(* if entries shared *)
groups[[i,4]]=Union[Flatten[Append[groups[[i,4]],groups[[j,4]]]]];
groups[[i,5]]=groups[[i,5]]<>";"<>groups[[j,5]];
groups[[i,6]]=groups[[i,6]]<>";"<>groups[[j,6]]; (* combines them *)
If[(* and marks later entry to be deleted *)
Length[groups[[j]]]==6,
groups[[j]]=Append[groups[[j]],"+"]
]
]
];
],
ProgressIndicator[i/grouplength]
]

(* Deletes entries already placed in a shared group *)
For[ 
i=grouplength,
i>0,
i--,
If[
Length[groups[[i]]]>6,(* The table started as 6 columns, so if there is more, there is a "+" delete mark *)
groups=Drop[groups,{i,i}]
]
]


(* Cleans up columns 5 and 6 *)
grouplength=Length[groups];
For[ 
i=1,
i<grouplength+1,
i++,
groups[[i,4]]=StringReplace[ToString[groups[[i,4]]],{"{"->"",", "->";","}"->""}];

groups[[i,5]]=Union[StringSplit[groups[[i,5]],";"]];
groups[[i,5]]=StringReplace[ToString[groups[[i,5]]],{"{"->"",", "->";","}"->""}];

groups[[i,6]]=Union[StringSplit[groups[[i,6]],";"]];
If[
Length[groups[[i,6]]]==1,
groups[[i,6]]=ToString[groups[[i,6]][[1]]],
groups[[i,6]]=StringReplace[ToString[groups[[i,6]]],{"{"->"",", "->";","}"->";"}];
groups[[i,6]]=StringReplace[groups[[i,6]],groups[[i,2]]<>";"->""];
If[
StringTake[groups[[i,6]],-1]==";",
groups[[i,6]]=StringDrop[groups[[i,6]],-1]
];
groups[[i,6]]=groups[[i,2]]<>";"<>groups[[i,6]]
]
]

Print["Finishing"];


(* ::Section:: *)
(*8. Write family rows*)


(* ::Text:: *)
(*For each family, the highest-iBAQ member becomes the family row: its MaxQuant ID, Protein IDs, and Protein symbols list all members (best symbol first), the best protein identifier gets the suffix "_family", and the description becomes "Family {...}". Unique-peptide counts and all iBAQ values of the members are summed into this row, and the other members are removed.*)


(* Writing shared groups *)

finaloutput=neweroutput;
finaloutputlength=Length[finaloutput];
width=Length[finaloutput[[1]]];
grouplength=Length[groups];

spectralcountcolumns={};
For[
k=1,
k<width+1,
k++,
If[
StringMatchQ[finaloutput[[1,k]],"Unique peptides *"],
spectralcountcolumns=Append[spectralcountcolumns,k]
]
];
spectralcountcolumnslength=Length[spectralcountcolumns];

iBAQcolumns={};
For[
k=1,
k<width+1,
k++,
If[
StringMatchQ[finaloutput[[1,k]],"iBAQ*"],
iBAQcolumns=Append[iBAQcolumns,k]
]
];
iBAQcolumnslength=Length[iBAQcolumns];



For[
i=2,
i<finaloutputlength+1,
i++,
(* The first (highest-iBAQ) member of each family becomes the family row; later members are added to it and then deleted *)
For[ (* add zeros to spectral counts *)
a=1,
a<spectralcountcolumnslength+1,
a++,
If[
finaloutput[[i,spectralcountcolumns[[a]]]]=="",
finaloutput[[i,spectralcountcolumns[[a]]]]=0
];
];

For[
j=1,
j<grouplength+1,
j++,
If[
MemberQ[StringSplit[groups[[j,4]],";"],ToString[finaloutput[[i,1]]]], (* if the entry is a member of a group *)
If[
Length[groups[[j]]]>6, 

(* if the first entry has already been made *)
finaloutput[[groups[[j,7]],4]]=finaloutput[[groups[[j,7]],4]]<>";"<>finaloutput[[i,4]];
finaloutput[[groups[[j,7]],5]]=finaloutput[[groups[[j,7]],5]]<>";"<>finaloutput[[i,5]];

For[ (* add spectral counts *)
a=1,
a<spectralcountcolumnslength+1,
a++,
finaloutput[[groups[[j,7]],spectralcountcolumns[[a]]]]=finaloutput[[groups[[j,7]],spectralcountcolumns[[a]]]]+finaloutput[[i,spectralcountcolumns[[a]]]];
];

For[ (* add iBAQ *)
a=1,
a<iBAQcolumnslength+1,
a++,
finaloutput[[groups[[j,7]],iBAQcolumns[[a]]]]=finaloutput[[groups[[j,7]],iBAQcolumns[[a]]]]+finaloutput[[i,iBAQcolumns[[a]]]];
];
finaloutput[[i]]=Append[finaloutput[[i]],1], (* mark for deletion *)

(* or else if the first entry has not been made *)
finaloutput[[i,1]]=groups[[j,4]]; (* add in all MaxQuant ids sharing >20% *)
finaloutput[[i,2]]=groups[[j,5]]; (* add in all Ensembl IDs *)
finaloutput[[i,3]]=groups[[j,6]]; (* add in all symbols *)
finaloutput[[i,7]]=groups[[j,4]]; (* add in all MaxQuant ids sharing >20%  *)
finaloutput[[i,9]]=groups[[j,3]]<>"_family"; (* Best protein Ensembl, indicating family *)
finaloutput[[i,10]]="Family {"<>finaloutput[[i,10]]<>"}"; (* Best protein description, indicating family *)
finaloutput[[i,11]]=groups[[j,6]]; (* add in all symbols *)
groups[[j]]=Append[groups[[j]],i] (* mark this group with line number so later iBAQ can be added *)
]
]
];

(* Column 4 and 5 entries need to be split, Union applied to order them, and then re-String-ed *)
finaloutput[[i,4]]=StringReplace[ToString[Union[StringSplit[finaloutput[[i,4]],";"]]],{"{"->"",", "->";","}"->""}];
finaloutput[[i,5]]=StringReplace[ToString[Union[StringSplit[finaloutput[[i,5]],";"]]],{"{"->"",", "->";","}"->""}];
finaloutput[[i,6]]=StringReplace[ToString[finaloutput[[i,6]]],{"{"->"",", "->";","}"->""}];
If[
Head[finaloutput[[i,7]]]==List,
finaloutput[[i,7]]=StringReplace[ToString[finaloutput[[i,7]]],{"{"->"",", "->";","}"->""}];
]
]

(* Drops other members of groups *)
For[
i=finaloutputlength,
i>0,
i--,
If[
Length[finaloutput[[i]]]>width,
finaloutput=Drop[finaloutput,{i,i}]
]
]

groupout=Prepend[groups,{"Best protein MaxQuant id","Best protein symbol","Best protein Ensembl ID","All MaxQuant ids in group","All Ensembl IDs in group","All symbols in group (best protein first)"}];

evidenceout=Drop[finaloutput,None,{6,-1}];
evidenceout=Drop[evidenceout,None,{2,4}];

finaloutput=Drop[finaloutput,None,{5}];


(* ::Section:: *)
(*9. Save the output files*)


(* ::Text:: *)
(*Writes _0_SYMBOLS_TO_ADD.csv, _1_GROUPS.csv, _2_EVIDENCE.csv, and _3_FINAL.csv to the input folder (see README.md for their contents).*)


NotebookSave[EvaluationNotebook[]]

Export[inputname<>"_0_SYMBOLS_TO_ADD.csv",symbolstoadd,"CSV"]
Export[inputname<>"_1_GROUPS.csv",groupout,"CSV"]
Export[inputname<>"_2_EVIDENCE.csv",evidenceout,"CSV"]
Export[inputname<>"_3_FINAL.csv",finaloutput,"CSV"]
Print["Steps 1-9 finished in ",Round[AbsoluteTime[]-starttime]," seconds"];


(* ::Section:: *)
(*10. Optional: look up new descriptions and symbols*)


(* ::Text:: *)
(*Looks up the identifiers in _0_SYMBOLS_TO_ADD.csv in the Ensembl table for the species (mouse: the Ensembl 104 BioMart export "Ensembl mouse v104.csv"; chicken: "Ensembl 78 chick_UPDATED_CLEAN.csv") and writes _0_SYMBOLS_TO_ADD_NEW_ABBRV.csv. Add the new entries to the abbreviation table in the reference folder and rerun steps 1-9. With an abbreviation table built from the same Ensembl release as the FASTA, only custom sequences should need this step.*)


(* Find new descriptions and symbols *)

symbolstoaddinputname=StringDrop[originalname,-4];
symbolstoaddinput=Import[basedirectory<>symbolstoaddinputname<>"_0_SYMBOLS_TO_ADD.csv", "CSV"];
symbolstoaddinputname=StringDrop[basedirectory<>symbolstoaddinputname<>"_0_SYMBOLS_TO_ADD.csv",-4];
symbolstoaddinputlength=Length[symbolstoaddinput];

Which[
species=="mouse",
(* Ensembl 104 BioMart export (header row; columns Gene stable ID, Transcript stable ID, Protein stable ID, Gene description, Gene name). Keeps the protein ID, the description without its [Source:...] tag and with a capital first letter, and the gene name in uppercase (the gene ID if there is no name) *)
cleandescription[d_]:=Module[{s=StringTrim[StringReplace[ToString[d],RegularExpression["\\s*\\[Source:[^\\]]*\\]"]->""]]},If[s=="","None",ToUpperCase[StringTake[s,1]]<>StringDrop[s,1]]];
ensemblabbv=Rest[Import[referencedirectory<>"Ensembl mouse v104.csv", "CSV"]];
ensemblabbv=Select[ensemblabbv,Length[#]>=5&&StringQ[#[[3]]]&&#[[3]]!=""&];
ensemblabbv=Map[{#[[3]],cleandescription[#[[4]]],ToUpperCase[If[ToString[#[[5]]]=="",ToString[#[[1]]],ToString[#[[5]]]]]}&,ensemblabbv];
ensemblabbv=GatherBy[ensemblabbv,First][[All,1]],
species=="chick",
ensemblabbv=Import[referencedirectory<>"Ensembl 78 chick_UPDATED_CLEAN.csv", "CSV"],
True,
Print["ERROR"]
];
ensemblabbvlength=Length[ensemblabbv];

For[
i=1,
i<symbolstoaddinputlength+1,
i++,
For[
j=1,
j<ensemblabbvlength+1,
j++,
If[
symbolstoaddinput[[i,1]]==ensemblabbv[[j,1]],
symbolstoaddinput[[i,2]]=ensemblabbv[[j,2]];
symbolstoaddinput[[i,3]]=ensemblabbv[[j,3]];
];
];
If[
Mod[i,100]==0,
Print["Replacing descriptions & abbrv on line ",i]
]
]

Export[symbolstoaddinputname<>"_NEW_ABBRV.csv",symbolstoaddinput,"Data"]

