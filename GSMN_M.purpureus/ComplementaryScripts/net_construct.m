initCobraToolbox;
load('ComplementaryData/BCC7051.mat')
BCCRaven = model;
BCCRaven.id='BCC';

for i = 1:numel(BCCRaven.metComps)
    if BCCRaven.metComps(i) == 0;
        BCCRaven.metComps(i) = 1;
    else
    end
end

blastNP1BCC=getBlast('NP1','ComplementaryData/NP1.fasta','BCC','ComplementaryData/BCC7051.fasta');

save('ComplementaryData/blastNP1BCC.mat','blastNP1BCC');

load('ComplementaryData/blastNP1BCC.mat');

NP1DraftFromBCC=getModelFromHomology({BCCRaven},blastNP1BCC,'NP1',{},2,false,10^-5,100);

rxnToAdd.rxns =setdiff(BCCRaven.rxns,NP1DraftFromBCC.rxns);
 
NP1DraftPlusBCC = addRxnsGenesMets(NP1DraftFromBCC,BCCRaven,rxnToAdd.rxns,...
    false,'additional rxns from BCC7051 model',2);

NP1DraftPlusBCC.equations = constructEquations(...
    NP1DraftPlusBCC,...
    1:length(NP1DraftPlusBCC.rxns));

length(NP1DraftPlusBCC.equations)

goodNP1DraftPlusBCC = NP1DraftPlusBCC

goodNP1DraftPlusBCC = setParam(goodNP1DraftPlusBCC,'obj',{'BCC7051biomass'},1);
sol = solveLP(goodNP1DraftPlusBCC,1);
printFluxes(goodNP1DraftPlusBCC, sol.x,true);
fprintf(['umax = ' num2str(sol.f*-1) ' per hour' '\n']);

model_NP1=contractModel(goodNP1DraftPlusBCC);
printModelStats(model_NP1,true,true);
%exportForGit(model_NP1,'model_NP1','',{'mat', 'txt', 'xlsx'});

%% STEP 3: GAP-FILLING AND POLISHING GSMM 
% 3.1 update grRules
model_NP1plus = model_NP1;
[~, newGrRules]=xlsread('ComplementaryData/Updated_NP1.xlsx','updated_grRules');
rxnID = newGrRules(2:end,1);
geneAssoc = newGrRules(2:end,2);
for i = 1:numel(rxnID)
    rxn = rxnID(i);
    new = geneAssoc{i};
    model_NP1plus = changeGeneAssoc(model_NP1plus,rxn,new,true);
end

% 3.1 update metabolite names
model_NP1plus2=model_NP1plus;
[~, textData1]=xlsread('ComplementaryData/Updated_NP1.xlsx','updated_MetNames');
metNames = struct();
metNames.old = textData1(2:end,1);
metNames.new = textData1(2:end,2);
[a, b]=ismember(model_NP1plus2.metNames,metNames.old);
I=find(a);
model_NP1plus2.metNames(I)=metNames.new(b(I));
printModelStats(model_NP1plus2,true,true);

% 3.1 update EC numbers
model_NP1plus3=model_NP1plus2;
[~, textData1]=xlsread('ComplementaryData/Updated_NP1.xlsx','updated_RxnECs');
updated_RxnECs = struct();
updated_RxnECs.rxns = textData1(2:end,1);
updated_RxnECs.new = textData1(2:end,2);
[a, b]=ismember(model_NP1plus3.rxns,updated_RxnECs.rxns);
I=find(a);
model_NP1plus3.eccodes(I)=updated_RxnECs.new(b(I));
model_NP1plus3=contractModel(model_NP1plus3);

printModelStats(model_NP1plus3,true,true);

% 3.1 update updated_RxnNames
model_NP1plus4=model_NP1plus3;
[~, textData1]=xlsread('ComplementaryData/Updated_NP1.xlsx','updated_RxnNames');
updated_RxnNames = struct();
updated_RxnNames.old = textData1(2:end,1);
updated_RxnNames.new = textData1(2:end,2);
[a, b]=ismember(model_NP1plus4.rxnNames,updated_RxnNames.old);
I=find(a);
model_NP1plus4.rxnNames(I)=updated_RxnNames.new(b(I));
model_NP1plus4=contractModel(model_NP1plus4);
printModelStats(model_NP1plus4,true,true);




sol = solveLP(model_NP1plus4,1);
printFluxes(model_NP1plus4, sol.x,true);
fprintf(['umax = ' num2str(sol.f*-1) ' per hour' '\n']);


%% STEP 4: ADD NEWLY-IDENTIFIED REACTIONS
% 4.1 Addition of new metabolites according to their presence in 
% newly-identified reactions to the network.

%blastNP1WV=getBlast('NP1','ComplementaryData/NP1.fasta','WV','ComplementaryData/A_oryzae.faa');
%save('ComplementaryData/blastNP1WV.mat','blastNP1WV');
%load('ComplementaryData/blastNP1WV.mat');

%iWV1346 = readCbModel('ComplementaryData/iWV1346.xml');
%iWV1346 = ravenCobraWrapper(iWV1346);
%iWV1346.id = 'WV';
%[~, textData1]=xlsread('ComplementaryData/updated_NP1.xlsx','updated_MetNames');
%metNames = struct();
%metNames.old = textData1(2:end,1);
%metNames.new = textData1(2:end,2);
%[a, b]=ismember(iWV1346.metNames,metNames.old);
%I=find(a);
%iWV1346.metNames(I)=metNames.new(b(I));

%NP1DraftFromWV = getModelFromHomology({iWV1346},blastNP1WV,'NP1',{},2,false,10^-5,100);
%NP1DraftFromWV.equations = constructEquations(NP1DraftFromWV);
%exportForGit(NP1DraftFromWV,'NP1DraftFromWV','','xlsx');
%rxns=setdiff(NP1DraftFromWV.rxns,model_NP1plus4.rxns);

new2=model_NP1plus4;
[~, SheetS]=xlsread('ComplementaryData/Updated_NP1.xlsx','new_Reactions');
NP1_newRxns2 = struct();
NP1_newRxns2.rxns = SheetS(2:end,1);
NP1_newRxns2.rxnNames = SheetS(2:end,2);
NP1_newRxns2.equations = SheetS(2:end,3);
NP1_newRxns2.eccodes = SheetS(2:end,4);
NP1_newRxns2.grRules = SheetS(2:end,5);
NP1_newRxns2.subSystems = SheetS(2:end,6);


new2 = addRxns(new2,NP1_newRxns2,3,'',true,true);
new2.equations = constructEquations(new2,1:length(new2.rxns));
for i = 1:numel(NP1_newRxns2.rxns)
    new2=setParam(new2,'ub',NP1_newRxns2.rxns(i),[1000]);
end

sol = solveLP(new2,1);
printFluxes(new2, sol.x, true);
fprintf(['umax = ' num2str(sol.f * -1) ' per hour\n']);

oldGenes = new2.genes(startsWith(new2.genes,'OLD_BCC_'));
new2 = removeGenes(new2,oldGenes);

exportForGit(new2,'new2','',{'mat', 'txt', 'xlsx'});
exportForGit(BCCRaven,'BCC','',{'mat', 'txt', 'xlsx'});
