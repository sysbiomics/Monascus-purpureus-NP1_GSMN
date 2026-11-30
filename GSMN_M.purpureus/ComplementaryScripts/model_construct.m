%% STEP 1: TEMPLATE MODEL PREPARATION
% Initially, the GSMM of Limosilactobacillus reuteri KUB-AC5 was prepared and used as 
% an intial template network.
initCobraToolbox;
load('ComplementaryData/BCC7051.mat')
BCCModel = model;
BCCCobra = ravenCobraWrapper(BCCModel);
BCCRaven = ravenCobraWrapper(BCCCobra);

% For parsing Cobra model to RAVEN model, we created a new argument of metComps 
% into the template model.
for i = 1:numel(AC5Raven.metComps)
    if AC5Raven.metComps(i) == 0;
        AC5Raven.metComps(i) = 1;
    else
    end
end

%% STEP 2: SEQUENCE ANALYSIS FOR CONSTRUCTING A METABOLIC NETWORK
% The genome sequences of L. fermentum KUB-D18 L. reuteri KUB-AC5 were retrieved
% from Yuke, H. et al., 2025, and Jatuponwiphat, T. et al., 2019, respectively. 
% Then, the pairwise orthologous genes were performed between L. fermentum KUB-D18 and 
% L. reuteri KUB-AC5 using the best bidirectional best hits (BBHs) from BLASTP.
blastD18AC5=getBlast('D18','ComplementaryData/D18.faa','iTN656','ComplementaryData/AC5.fasta');

save('ComplementaryData/blastD18AC5.mat','blastD18AC5');

load('ComplementaryData/blastD18AC5.mat');

% The identified orthologous genes were implemented to generate an initial metabolic 
% network of L. fermentum KUB-D18 metabolism based on a set of existing genes, 
% reactions and metabolites in the template.
D18DraftFromAC5=getModelFromHomology({AC5Raven},blastD18AC5,'D18',{},2,false,10^-5,100);

% Non-gene-associated reactions, including spontaneous, transport and exchange reactions 
% and literature-based metabolic activities, were manually curated and
% added for optimizing global connectivity and feasibility of the metabolic network.
rxnToAdd.rxns =setdiff(AC5Raven.rxns,D18DraftFromAC5.rxns);
 
D18DraftPlusAC5 = addRxnsGenesMets(D18DraftFromAC5,AC5Raven,rxnToAdd.rxns,...
    false,'additional rxns from AC5 model',2);

goodD18DraftPlusAC5 = D18DraftPlusAC5

goodD18DraftPlusAC5 = setParam(goodD18DraftPlusAC5,'obj',{'AC5_BIOMASS'},1);
sol = solveLP(goodD18DraftPlusAC5,1);
printFluxes(goodD18DraftPlusAC5, sol.x,true);
fprintf(['umax = ' num2str(sol.f*-1) ' per hour' '\n']);

model_D18=contractModel(goodD18DraftPlusAC5);
printModelStats(model_D18,true,true);

%% STEP 3: GAP-FILLING AND POLISHING GSMM 
% 3.1 update grRules
model_d18plus = model_D18;
[~, newGrRules]=xlsread('ComplementaryData/updated_d18.xlsx','updated_grRules');
rxnID = newGrRules(2:end,1);
geneAssoc = newGrRules(2:end,2);
for i = 1:numel(rxnID)
rxn = rxnID(i);
new = geneAssoc{i};
model_d18plus = changeGeneAssoc(model_d18plus,rxn,new,true);
end

% 3.1 update metabolite names
model_d18plus2=model_d18plus;
[~, textData1]=xlsread('ComplementaryData/updated_d18.xlsx','updated_MetNames');
metNames = struct();
metNames.old = textData1(2:end,1);
metNames.new = textData1(2:end,2);
[a, b]=ismember(model_d18plus2.metNames,metNames.old);
I=find(a);
model_d18plus2.metNames(I)=metNames.new(b(I));
printModelStats(model_d18plus2,true,true);

% 3.1 update EC numbers
model_d18plus3=model_d18plus2;
[~, textData1]=xlsread('ComplementaryData/updated_d18.xlsx','updated_RxnECs');
updated_RxnECs = struct();
updated_RxnECs.rxns = textData1(2:end,1);
updated_RxnECs.new = textData1(2:end,2);
[a, b]=ismember(model_d18plus3.rxns,updated_RxnECs.rxns);
I=find(a);
model_d18plus3.eccodes(I)=updated_RxnECs.new(b(I));
model_d18plus3=contractModel(model_d18plus3);

printModelStats(model_d18plus3,true,true);

% 3.1 update updated_RxnNames
model_d18plus4=model_d18plus3;
[~, textData1]=xlsread('ComplementaryData/updated_d18.xlsx','updated_RxnNames');
updated_RxnNames = struct();
updated_RxnNames.old = textData1(2:end,1);
updated_RxnNames.new = textData1(2:end,2);
[a, b]=ismember(model_d18plus4.rxnNames,updated_RxnNames.old);
I=find(a);
model_d18plus4.rxnNames(I)=updated_RxnNames.new(b(I));
model_d18plus4=contractModel(model_d18plus4);
printModelStats(model_d18plus4,true,true);

sol = solveLP(model_d18plus4,1);
printFluxes(model_d18plus4, sol.x,true);
fprintf(['umax = ' num2str(sol.f*-1) ' per hour' '\n']);

%% STEP 4: ADD NEWLY-IDENTIFIED REACTIONS
% 4.1 Addition of new metabolites according to their presence in 
% newly-identified reactions to the network.
%BlastD18ATCC=getBlast('D18','ComplementaryData/D18.faa','ATCC','ComplementaryData/ATCC.fasta');
%save('ComplementaryData/BlastD18ATCC.mat','BlastD18ATCC');
%load('ComplementaryData/BlastD18ATCC.mat');
%i14931c = readCbModel('ComplementaryData/Lactobacillus_fermentum_ATCC_14931.mat');
%i14931r = ravenCobraWrcapper(i14931c);
%i14931r.id = 'ATCC';
%[~, textData1]=xlsread('ComplementaryData/updated_d18.xlsx','updated_MetNames');
%metNames = struct();
%metNames.old = textData1(2:end,1);
%metNames.new = textData1(2:end,2);
%[a, b]=ismember(i14931r.metNames,metNames.old);
%I=find(a);
%i14931r.metNames(I)=metNames.new(b(I));
%D18DraftFromATCC = getModelFromHomology({i14931r},BlastD18ATCC,'D18',{},2,false,10^-5,100);
%D18DraftFromATCC.equations = constructEquations(D18DraftFromATCC);
% check and repair the format of model.subSystems 
%for i = 1:numel(D18DraftFromATCC.subSystems)
%    entry = D18DraftFromATCC.subSystems{i};
%       if isempty(entry)
%        D18DraftFromATCC.subSystems{i} = {''};
%    elseif ischar(entry)
%        D18DraftFromATCC.subSystems{i} = {entry};  
%    elseif iscell(entry) && ~all(cellfun(@ischar, entry))
%        D18DraftFromATCC.subSystems{i} = {''};
%    elseif ~iscell(entry)
%        D18DraftFromATCC.subSystems{i} = {''};
%    end
%end
%exportForGit(D18DraftFromATCC,'D18DraftFromATCC','','xlsx');
%rxns=setdiff(D18DraftFromATCC.rxns,model_d18plus4.rxns);

[~, newMets]=xlsread('ComplementaryData/updated_d18.xlsx','new_Metabolites');
existingMets = model_d18plus4.mets;
existingMetNames = model_d18plus4.metNames;
existingComps = model_d18plus4.metComps;
compartments = model_d18plus4.comps;
compID_c = find(strcmp(compartments, 'c'));  % 找到‘c’ compartment编号
allIDs = newMets(2:end,1);
allNames = newMets(2:end,2);
allFormulas = newMets(2:end,3);
validIdx = [];
for i = 1:length(allIDs)
    id = allIDs{i};
    name = allNames{i};
    isIDexist = any(strcmp(existingMets, id));
    isNameInC = any(strcmp(existingMetNames, name) & (existingComps == compID_c));
    if ~(isIDexist || isNameInC)
        validIdx(end+1) = i; %#ok<AGROW>
    end
end
metsToAdd = struct();
metsToAdd.mets = allIDs(validIdx);
metsToAdd.metNames = allNames(validIdx);
metsToAdd.metFormulas = allFormulas(validIdx);
metsToAdd.compartments = 'c';
model_d18new = model_d18plus4;
new1 = addMets(model_d18new, metsToAdd);

[~, SheetS]=xlsread('ComplementaryData/updated_d18.xlsx','new_Reactions2');
d18_newRxns2 = struct();
d18_newRxns2.rxns = SheetS(2:end,1);
d18_newRxns2.rxnNames = SheetS(2:end,2);
d18_newRxns2.equations = SheetS(2:end,3);
d18_newRxns2.eccodes = SheetS(2:end,4);
d18_newRxns2.grRules = SheetS(2:end,5);
d18_newRxns2.subSystems = SheetS(2:end,6);

new2 = addRxns(new1, d18_newRxns2, 3, '', true, true);
for i = 1:numel(d18_newRxns2.rxns)
    new2 = setParam(new2, 'ub', d18_newRxns2.rxns{i}, 1000);
end
model_d18new = new2;

sol = solveLP(new2,1);
printFluxes(new2, sol.x, true);
fprintf(['umax = ' num2str(sol.f * -1) ' per hour\n']);


%% STEP 5: ADD BIOMASS REACTIONS OF KUB-D18
[~, SheetS]=xlsread('ComplementaryData/updated_d18.xlsx','add_BiomassD18');
add_BiomassD18 = struct();
add_BiomassD18.rxns = SheetS(2:end,1);
add_BiomassD18.rxnNames = SheetS(2:end,2);
add_BiomassD18.equations = SheetS(2:end,3);
new3 = addRxns(new2,add_BiomassD18,2,'c',true,false);
for i = 1:numel(add_BiomassD18.rxns)
new3=setParam(new3,'lb',add_BiomassD18.rxns(i),[0]);
new3=setParam(new3,'ub',add_BiomassD18.rxns(i),[1000]);
end
rxnsToRemove = {'AC5_BIOMASS','AC5_DNA','AC5_GROWTH','AC5_PROTEIN',...
'AC5_RNA'};
new4max = removeReactions(new3,rxnsToRemove,true,...
true,true);
new4maxa = setParam(new4max,'obj','D18_GROWTH',1);

sol = solveLP(new4maxa);
printFluxes(new4maxa, sol.x);
fprintf(['umax = ' num2str(sol.f*-1) ' per hour' '\n']);

%% STEP 6: SUBSYSTEMS CHARACTERIZATION
%model=importExcelModel('ComplementaryData/iTN656.xlsx');
%characterizedSubsystems = struct();
%characterizedSubsystems.rxns = model.rxns;
%characterizedSubsystems.subSystems =model.subSystems;
%save('ComplementaryData/characterizedSubsystems.mat','characterizedSubsystems');

load('ComplementaryData/characterizedSubsystems.mat');
[a, b]=ismember(new4maxa.rxns,characterizedSubsystems.rxns);
I=find(a);
New4maxa.subSystems(I)=characterizedSubsystems.subSystems(b(I));
printModelStats(new4maxa,true,true);



exchangeRxns = setdiff(getExchangeRxns(new4maxa,'both'),'D18_GROWTH');
rxnsToRemove = exchangeRxns;
new4maxs = removeReactions(new4maxa,rxnsToRemove,true,...
true,true);

metNames=getMetsInComp(new4maxs,'e');
[new4maxsIN, addedRxns] = addExchangeRxns(new4maxs,'both',new4maxs.mets(metNames));
new4maxsIN.equations = constructEquations(new4maxsIN);
for i = 1:numel(addedRxns)
new4maxsIN=setParam(new4maxsIN,'lb',addedRxns(i),[-1000]);
new4maxsIN=setParam(new4maxsIN,'ub',addedRxns(i),[1000]);
end

for i = 1:numel(new4maxsIN.rxns)
if new4maxsIN.rev(i) == 1
new4maxsIN=setParam(new4maxsIN,'lb',new4maxsIN.rxns(i),[-1000]);
else
new4maxsIN=setParam(new4maxsIN,'lb',new4maxsIN.rxns(i),[0])
end
end

rxnsToRemove = { ...
    'HL_ALATA_L' 'EXC_BOTH_for_e' 'LTA_total' ...
    'THRt2' 'EXC_BOTH_ribflv_e' ...
    'EXC_BOTH_gua_e' 'EXC_BOTH_ura_e' ...
    'EXC_BOTH_ade_e' 'EXC_BOTH_thymd_e' 'EXC_BOTH_ins_e' ...
    'HL_PPK2' 'THMDt2r' 'HL_GALt2' 'HL_ALAALAr' ...
    'EXC_BOTH_ocdcea_e' 'EXC_BOTH_m_0006' 'EXC_BOTH_m_0002' ...
    'EXC_BOTH_m_0003' 'EXC_BOTH_m_0004' 'EXC_BOTH_hista_e' ...
    'EXC_BOTH_nh4_e' 'EXC_BOTH_Levan_L'};
[found, idx] = ismember(rxnsToRemove, new4maxsIN.rxns);
rxnsToRemoveValid = rxnsToRemove(found);
new4maxsIN2 = removeReactions(new4maxsIN, rxnsToRemoveValid, true, true, true);

c={'ATPS3r''HL_ADK2' 'HL_ADK4' 'CBMKr'...
'HL_ALATA_L' 'DTMPK' 'CYTK1' 'CYTK2' 'GK1'...
'NDPK9' 'NDPK8' 'NDPK7' 'NDPK6' 'NDPK5' 'NDPK1'...
'NDPK4' 'NDPK3' 'NDPK2' 'PPK2r' 'UMPK' 'ADK1' 'ASPK'...
'PFK' 'R08572' 'R02971' 'R04391' 'R01547' 'HL_ADADir' 'HL_GALKr'};
[a, b]=ismember(new4maxsIN2.rxns,c);
I=find(a);
new4maxsIN2.rev(I)=0;
model=simplifyModel(new4maxsIN2,true,true,true,false);
reducedModel=deleteUnusedGenes(model);

for i = 1:numel(reducedModel.rxns)
if reducedModel.rev(i) == 1
reducedModel=setParam(reducedModel,'lb',reducedModel.rxns(i),[-1000])
reducedModel=setParam(reducedModel,'ub',reducedModel.rxns(i),[1000])
else
reducedModel=setParam(reducedModel,'lb',reducedModel.rxns(i),[0])
reducedModel=setParam(reducedModel,'ub',reducedModel.rxns(i),[1000])
end
end

new30 = setParam(reducedModel,'obj','D18_GROWTH',1); 
new301 = setParam(new30,'eq',{'ATPM'},[0.37]); 
solx = solveLP(new301);
printFluxes(new301, solx.x);
fprintf(['umax = ' num2str(solx.f*-1) ' per hour' '\n']);

exchangeRxns=getExchangeRxns(new301);
man={'SHCHD2' 'UPP3MT' 'COPREC2MT' 'COPRECT' 'ARBt2' 'R01547'};
[a, b]=ismember(new301.rxns,exchangeRxns);
I=find(a);
new301.subSystems(I)={'exchange'};

[a, b]=ismember(new301.rxns,man);
I=find(a);
new301.subSystems(I)={'unclassified'};

new301.rxnNotes=new301.subSystems;
new301model=new301;
new301model.subSystems=cell(numel(new301model.rxns),1);
for i=1:numel(new301model.rxns)
new301model.subSystems{i,1}=cellstr(new301model.rxnNotes{i})
end
new301model.rxnNotes=cell(numel(new301model.rxns),1);



new4maxsOUT=new301model;

rxnsToRemove = {'ACTNdiff', 'ALOX','3HPPt','EXC_BOTH_3hpp_e',...
'ACALDt','AACPS4','AACPS5','AACPS182','NH4DISex','Cuabc','RBLK2',...
'DIACTt','EXC_BOTH_diact_e','EXC_BOTH_m_0005','EXC_BOTH_fe2_e',...
'tr_fe2','FORt','PYRt2','SUCCt2r','EXC_BOTH_k_e',...
'EXC_BOTH_Levan','EXC_BOTH_mg2_e','EXC_BOTH_mn2_e','EXC_BOTH_m_0007',...
'FA181tr','EXC_BOTH_pyr_e','EXC_BOTH_na1_e','EXC_BOTH_succ_e',...
'EXC_BOTH_so4_e','EXC_BOTH_actn__R_e','EXC_BOTH_acald_e',...
'EXC_BOTH_drib_e','EXC_BOTH_dha_e','EXC_BOTH_glyb_e',...
'HISTAap','EXC_BOTH_ptrc_e','EXC_BOTH_m_0226'};
rxnsExist = intersect(rxnsToRemove, new4maxsOUT.rxns);
rxnsMissing = setdiff(rxnsToRemove, new4maxsOUT.rxns);
if ~isempty(rxnsMissing)
    fprintf('gap：\n');
    disp(rxnsMissing');
end
remodel_D18 = removeReactions(new4maxsOUT, rxnsExist, true, true, true);


model_final=remodel_D18;

%fix and export
illegalTerms = {'or', 'and', 'OR', 'AND', '', ' '};
model_final.genes = setdiff(model_final.genes, illegalTerms, 'stable');

numRxns = numel(model_final.rxns);
numGenes = numel(model_final.genes);
model_final.rxnGeneMat = sparse(numRxns, numGenes);

for i = 1:numRxns
    if ~isempty(model_final.grRules{i})
        tokens = regexp(model_final.grRules{i}, '[\w\-\.]+', 'match');
        [~, geneIdx] = intersect(model_final.genes, tokens);
        if ~isempty(geneIdx)
            model_final.rxnGeneMat(i, geneIdx) = 1;
        end
    end
end

model_final.grRules = strrep(model_final.grRules, ' or or ', ' or ');
model_final.grRules = strrep(model_final.grRules, '(or ', '(');
model_final.grRules = strrep(model_final.grRules, ' or)', ')');

bad_idx = strcmp(model_final.genes, 'or');
if any(bad_idx)
    model_final.genes(bad_idx) = [];
    model_final = buildRxnGeneMat(model_final); 
end

[~, textData] = xlsread('ComplementaryData/updated_d18.xlsx','subSystem');

rxnList = textData(2:end,1);
newSubs = textData(2:end,2);

assert(isfield(model_final,'subSystems'), 'Model has no subSystems field');
assert(numel(model_final.subSystems) == numel(model_final.rxns), ...
       'subSystems length does not match rxns');

[tf, loc] = ismember(rxnList, model_final.rxns);

idx_model  = loc(tf);
idx_excel = find(tf);


valid = ~cellfun(@isempty, newSubs(idx_excel));

model_final.subSystems(idx_model(valid)) = newSubs(idx_excel(valid));
for i = 1:numel(model_final.subSystems)

    s = model_final.subSystems{i};

    if ischar(s) || isstring(s)
        model_final.subSystems{i} = {char(s)};

    elseif isempty(s)
        model_final.subSystems{i} = {'Unknown'};

    elseif iscell(s)
        while iscell(s) && numel(s) == 1 && iscell(s{1})
            s = s{1};
        end
        s = s(~cellfun(@isempty, s));

        if isempty(s)
            model_final.subSystems{i} = {'Unknown'};
        else
            model_final.subSystems{i} = cellfun(@char, s, 'UniformOutput', false);
        end
    else
        model_final.subSystems{i} = {'Unknown'};
    end
end


model_final.id= 'iTN629';
model_final.name = 'Limosilactobacillus fermentum KUB-D18 GSMM';
exportForGit(model_final,'iYH629','',{'mat', 'txt', 'xlsx'});

sol = solveLP(model_final,1);
printFluxes(model_final, sol.x, true);
fprintf(['umax = ' num2str(sol.f * -1) ' per hour\n']);

%[T_result, m_calibrated] = calibrate_and_validate();
%Double_Validation(m_calibrated)
%exportForGit(m_calibrated,'iYH629','',{'mat', 'txt', 'xlsx'});
%writeCbModel(m_calibrated, 'fileName', 'model/xml/iYH629.xml', 'format', 'sbml');
%run_TRFBA_Eflux_Hetero()