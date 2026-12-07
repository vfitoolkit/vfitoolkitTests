function TableI=GP2002_PSIDDataWork(psidJob,importedFile,fulldataload,psidOptions)
% GP2002 Table I: variances of permanent and transitory income shocks, by occupation and education, from the PSID.
%
% GP2002 (pg 61) estimate these "using the PSID and the GMM methodology of Carroll and Samwick (1997)", redoing
% Carroll-Samwick's calculation with the occupation groups regrouped to match the CEX (footnote 22: Service, Farming,
% Armed Forces and Self-Employed [managers] dropped). We follow Carroll & Samwick (1997, JME 40, Section 3 and Appendix):
%
% Sample (CS Appendix A.1):
%   - PSID waves 1982-1988 = income years 1981-1987 (CS: "income data for the years 1981-1987"; the PSID reports in
%     wave w the income of year w-1).
%   - SRC sample only: CS exclude "the PSID's poverty sample" (SEO); 1968 interview number <= 2930.
%   - Intact households: the same individual is head (sequence number 1, relationship to head 1 or 10) in all seven
%     waves, and the spouse ('wife', relationship 2, 20 or 22, in the FU) is the same individual in all seven waves, or
%     there is no spouse in any of them.
%   - Head aged 25-57 in 1981 (the age range of CS Table 1; age = age at the 1982 interview minus one).
%   - Income positive in every year, and at least 20% of the household's 1981-87 average in every year.
%   - Group designations are those of the head in the first year (CS Table 1 note 1): occupation, self-employment,
%     education and industry reported in the 1982 wave. Households with no valid occupation (head not working, NA),
%     education (NA) or industry (NA) are dropped, as are Armed Forces occupations (1970 codes 580-590); CS Table 1 has
%     every household in one occupation and one education group.
%
% Income (CS pg 44-45): total household non-capital income = labor income of head, wife and other FU members, transfer
% income (welfare, SSI, food stamps, unemployment insurance, social security, ...) of head, wife and others. In the PSID:
% head labor income + wife labor income + transfer income of head and wife + taxable income of others in the FU +
% transfer income of others in the FU + value of food stamps. (Taxable income of others includes their asset income;
% the PSID does not split it out for others in every wave, and it is small.) Top codes are kept as amounts. No deflator:
% the first-stage regression has year dummies.
%
% First stage (CS pg 46): regress log income on age, occupation, education, industry, demographics and age
% interactions, and adjust for economy-wide growth. We run pooled OLS of log Y_it on a cubic in age (age_it, the
% head's age in income year t), CS occupation dummies (8 groups), education dummies (6), industry dummies (12),
% married, white, female head, number of children, occupation x (age, age^2), education x (age, age^2), and year
% dummies. r_it is the residual.
%
% Second stage (CS Appendix A.2): for each household the nine squared differences v_d=(r_{t+d}-r_t)^2 with d>=3 (robust
% to MA(2) transitory shocks): d=5 (1981-86, 1982-87), d=4 (1981-85, 1982-86, 1983-87), d=3 (1981-84, 1982-85,
% 1983-86, 1984-87). OLS household by household of v on [d, 2] gives s_u^2 (permanent) and s_e^2 (transitory). Table I
% reports the group means; standard errors are std/sqrt(N).
%
% Inputs: psidJob, e.g. './Data/PSID/J367878', a PSID individual-level extract (family and individual files merged) with
%         the variables below, in ImportPSIDdata format (.txt, _codebook.xml, _sps.txt, _formats_sps.txt).
%         importedFile, e.g. './Data/GP2002_PSIDimported.mat': the imported variables (one row per individual, before any
%         sample selection).
%         fulldataload: 1 = import the raw extract (ImportPSIDdata holds every variable of the extract as strings, more than
%         3GB of memory, and is slow) and save the imported variables to importedFile; 0 = load them from importedFile.

nYears=7; % income years 1981-1987 = waves 1982-1988

% PSID variable names, waves 1982-1988
InterviewNumberNames={'ER30373','ER30399','ER30429','ER30463','ER30498','ER30535','ER30570'};
SequenceNumberNames={'ER30374','ER30400','ER30430','ER30464','ER30499','ER30536','ER30571'};
RelationToHeadNames={'ER30375','ER30401','ER30431','ER30465','ER30500','ER30537','ER30572'};
AgeOfHeadNames={'V8352','V8961','V10419','V11606','V13011','V14114','V15130'};
SexOfHeadNames={'V8353','V8962','V10420','V11607','V13012','V14115','V15131'};
HeadLaborIncomeNames={'V8690','V9376','V11023','V12372','V13624','V14671','V16145'};
WifeLaborIncomeNames={'V8273','V8881','V10263','V11404','V12803','V13905','V14920'};
TransferIncomeHeadWifeNames={'V8301','V8909','V10305','V11461','V12868','V13970','V14985'};
OthersTaxableIncomeNames={'V8318','V8926','V10382','V11561','V12968','V14070','V15085'};
OthersTransferIncomeNames={'V8331','V8939','V10396','V11577','V12984','V14086','V15101'};
FoodStampsNames={'V8260','V8868','V10239','V11379','V12778','V13880','V14895'};
NumberOfChildrenNames={'V8355','V8964','V10422','V11609','V13014','V14117','V15133'};
MaritalStatusNames={'V8711','V9419','V11065','V12426','V13665','V14712','V16187'};
% Wave 1982 only (group designations)
EducationName={'V8709'}; % bracket: 1 0-5 grades, 2 6-8, 3 9-11, 4 12, 5 12 plus nonacademic training, 6 college no degree, 7 BA, 8 advanced degree, 9 NA
OccupationName={'V8380'}; % 3-digit 1970 census code, head currently employed (0 inap., 999 NA)
WorkSelfName={'V8375'}; % 1 someone else, 2 both, 3 self only
IndustryName={'V8381'}; % 3-digit 1970 census code (0 inap., 999 NA)
RaceName={'V8723'}; % 1 white, 2 black, 3 Spanish-American, 7 other, 9 NA

%% Import (fulldataload=1), or load the previously imported variables (fulldataload=0)
if fulldataload==1
    PSIDraw=ImportPSIDdata(psidJob,psidOptions); % ImportPSIDrandomize test copy: psidOptions.datatype
    id1968=PSIDpanelmatrixfromVarNames(PSIDraw,{'ER30001'});
    personNumber=PSIDpanelmatrixfromVarNames(PSIDraw,{'ER30002'});
    InterviewNumber=PSIDpanelmatrixfromVarNames(PSIDraw,InterviewNumberNames);
    SequenceNumber=PSIDpanelmatrixfromVarNames(PSIDraw,SequenceNumberNames);
    RelationToHead=PSIDpanelmatrixfromVarNames(PSIDraw,RelationToHeadNames);
    AgeOfHead=PSIDpanelmatrixfromVarNames(PSIDraw,AgeOfHeadNames);
    SexOfHead=PSIDpanelmatrixfromVarNames(PSIDraw,SexOfHeadNames);
    HeadLaborIncome=PSIDpanelmatrixfromVarNames(PSIDraw,HeadLaborIncomeNames);
    WifeLaborIncome=PSIDpanelmatrixfromVarNames(PSIDraw,WifeLaborIncomeNames);
    TransferIncomeHeadWife=PSIDpanelmatrixfromVarNames(PSIDraw,TransferIncomeHeadWifeNames);
    Education=PSIDpanelmatrixfromVarNames(PSIDraw,EducationName);
    Occupation=PSIDpanelmatrixfromVarNames(PSIDraw,OccupationName);
    WorkSelf=PSIDpanelmatrixfromVarNames(PSIDraw,WorkSelfName);
    OthersTaxableIncome=PSIDpanelmatrixfromVarNames(PSIDraw,OthersTaxableIncomeNames);
    OthersTransferIncome=PSIDpanelmatrixfromVarNames(PSIDraw,OthersTransferIncomeNames);
    FoodStamps=PSIDpanelmatrixfromVarNames(PSIDraw,FoodStampsNames);
    NumberOfChildren=PSIDpanelmatrixfromVarNames(PSIDraw,NumberOfChildrenNames);
    MaritalStatus=PSIDpanelmatrixfromVarNames(PSIDraw,MaritalStatusNames);
    Industry=PSIDpanelmatrixfromVarNames(PSIDraw,IndustryName);
    Race=PSIDpanelmatrixfromVarNames(PSIDraw,RaceName);
    clear PSIDraw
    save(importedFile,'id1968','personNumber','InterviewNumber','SequenceNumber','RelationToHead','AgeOfHead','SexOfHead','HeadLaborIncome','WifeLaborIncome', ...
        'TransferIncomeHeadWife','Education','Occupation','WorkSelf','OthersTaxableIncome','OthersTransferIncome','FoodStamps','NumberOfChildren','MaritalStatus','Industry','Race')
else
    load(importedFile,'id1968','personNumber','InterviewNumber','SequenceNumber','RelationToHead','AgeOfHead','SexOfHead','HeadLaborIncome','WifeLaborIncome', ...
        'TransferIncomeHeadWife','Education','Occupation','WorkSelf','OthersTaxableIncome','OthersTransferIncome','FoodStamps','NumberOfChildren','MaritalStatus','Industry','Race')
end

nInd=length(id1968);
personID=1000*id1968+personNumber;

%% Sample
% Heads in every wave 1982-1988 (relationship to head: 1 to 1982, 10 from 1983)
isHead=(SequenceNumber==1) & (InterviewNumber>0);
isHead(:,1)=isHead(:,1) & (RelationToHead(:,1)==1);
isHead(:,2:end)=isHead(:,2:end) & (RelationToHead(:,2:end)==10);
headAllYears=all(isHead,2) & (id1968<=2930); % SRC sample only

% Spouse of each head in each wave: the individual in the same family (same interview number), in the FU (sequence
% number 1-20), with relationship 'wife' (2 to 1982; 20 legal wife, 22 cohabitor from 1983)
isWife=(SequenceNumber>=1) & (SequenceNumber<=20) & (InterviewNumber>0);
isWife(:,1)=isWife(:,1) & (RelationToHead(:,1)==2);
isWife(:,2:end)=isWife(:,2:end) & ismember(RelationToHead(:,2:end),[20,22]);
wifeID=zeros(nInd,nYears); % personID of the head's wife in each wave (0 if none), on the head's row
for tt=1:nYears
    headRows=find(isHead(:,tt));
    wifeRows=find(isWife(:,tt));
    [found,loc]=ismember(InterviewNumber(headRows,tt),InterviewNumber(wifeRows,tt));
    wifeID(headRows(found),tt)=personID(wifeRows(loc(found)));
end
intact=headAllYears & all(wifeID==wifeID(:,1),2);

% Income, income years 1981-1987
Income=HeadLaborIncome+WifeLaborIncome+TransferIncomeHeadWife+OthersTaxableIncome+OthersTransferIncome+FoodStamps;

ageIn1981=AgeOfHead(:,1)-1;
inSample=intact & (ageIn1981>=25) & (ageIn1981<=57);
inSample=inSample & all(Income>0,2);
inSample=inSample & all(Income>=0.2*mean(Income,2),2);

% Occupation groups (Carroll-Samwick Table 1), 1970 census codes, head in the 1982 wave:
%   1 Professional and technical (001-195); 2 Managers, not self-employed (201-245); 3 Self-employed managers (201-245,
%   works for self only or for self and someone else); 4 Clerical and sales (260-395); 5 Craftsmen (401-575, 600);
%   6 Operatives and laborers (601-785); 7 Farmers and farm laborers (801-824); 8 Service workers (901-984)
% Armed Forces (580-590), no occupation (0) and NA (999) are not in any group.
occGroup=zeros(nInd,1);
occGroup(Occupation>=1 & Occupation<=195)=1;
occGroup(Occupation>=201 & Occupation<=245 & WorkSelf==1)=2;
occGroup(Occupation>=201 & Occupation<=245 & (WorkSelf==2 | WorkSelf==3))=3;
occGroup(Occupation>=260 & Occupation<=395)=4;
occGroup((Occupation>=401 & Occupation<=575) | Occupation==600)=5;
occGroup(Occupation>=601 & Occupation<=785)=6;
occGroup(Occupation>=801 & Occupation<=824)=7;
occGroup(Occupation>=901 & Occupation<=984)=8;
% Education groups (Carroll-Samwick Table 1): 1 0-8 grades (brackets 1,2); 2 9-12 grades (3); 3 High school diploma
% (4,5); 4 Some college, no degree (6); 5 College degree (7); 6 Some advanced education (8)
educGroup=zeros(nInd,1);
educGroup(Education==1 | Education==2)=1;
educGroup(Education==3)=2;
educGroup(Education==4 | Education==5)=3;
educGroup(Education==6)=4;
educGroup(Education==7)=5;
educGroup(Education==8)=6;
% Industry groups (Carroll-Samwick Table 1), 1970 census codes
indGroup=zeros(nInd,1);
indGroup(Industry>=17 & Industry<=29)=1;   % Agriculture, forestry, fishing
indGroup(Industry>=47 & Industry<=57)=2;   % Mining
indGroup(Industry>=67 & Industry<=78)=3;   % Construction
indGroup(Industry>=107 & Industry<=398)=4; % Manufacturing
indGroup(Industry>=407 & Industry<=479)=5; % Transportation, communication, and utilities
indGroup(Industry>=507 & Industry<=698)=6; % Wholesale and retail trade
indGroup(Industry>=707 & Industry<=718)=7; % Finance, insurance and real estate
indGroup(Industry>=727 & Industry<=759)=8; % Business and repair services
indGroup(Industry>=769 & Industry<=798)=9; % Personal services
indGroup(Industry>=807 & Industry<=809)=10; % Entertainment and recreation services
indGroup(Industry>=828 & Industry<=897)=11; % Professional and related services
indGroup(Industry>=907 & Industry<=937)=12; % Public administration
inSample=inSample & (occGroup>0) & (educGroup>0) & (indGroup>0) & (Race~=9) & all(MaritalStatus~=9,2);

fprintf('GP2002_PSIDDataWork: SRC heads in all waves 1982-88: %i; intact: %i; final sample: %i households \n',sum(headAllYears),sum(intact),sum(inSample))

%% First stage: pooled OLS of log income on characteristics, residuals r_it
nHH=sum(inSample);
logY=log(Income(inSample,:));
age=ageIn1981(inSample)+(0:nYears-1); % head's age in each income year 1981-1987
occ=occGroup(inSample);
educ=educGroup(inSample);
ind=indGroup(inSample);
married=double(MaritalStatus(inSample,:)==1);
white=double(Race(inSample)==1);
female=double(SexOfHead(inSample,:)==2);
kids=NumberOfChildren(inSample,:);

% Stack as household-years, years 1981,...,1987 in blocks
yvec=logY(:);
agevec=age(:)/10; % scaled to keep the cubic well conditioned
occvec=repmat(occ,nYears,1);
educvec=repmat(educ,nYears,1);
indvec=repmat(ind,nYears,1);
yearvec=kron((1:nYears)',ones(nHH,1));
X=[ones(nHH*nYears,1), agevec, agevec.^2, agevec.^3, married(:), repmat(white,nYears,1), female(:), kids(:)];
for oo=2:8 % occupation dummies (group 1 omitted), and their interactions with age and age^2
    X=[X, (occvec==oo), (occvec==oo).*agevec, (occvec==oo).*agevec.^2];
end
for ee=2:6 % education dummies (group 1 omitted), and their interactions with age and age^2
    X=[X, (educvec==ee), (educvec==ee).*agevec, (educvec==ee).*agevec.^2];
end
for ii=2:12 % industry dummies (group 1 omitted)
    X=[X, (indvec==ii)];
end
for tt=2:nYears % year dummies (1981 omitted): economy-wide growth
    X=[X, (yearvec==tt)];
end
X=double(X);
X=X(:,any(X~=0,1)); % drop dummies for groups with no households (e.g. an industry absent from the sample)
coeffs=X\yvec;
r=reshape(yvec-X*coeffs,nHH,nYears); % residual log income, households x years 1981-1987

%% Second stage: household-by-household OLS of v_d=(r_{t+d}-r_t)^2 on [d, 2]
% The nine (t, t+d) pairs, years numbered 1 (1981) to 7 (1987)
pairs=[1,6; 2,7; 1,5; 2,6; 3,7; 1,4; 2,5; 3,6; 4,7];
dvec=pairs(:,2)-pairs(:,1);
V=(r(:,pairs(:,2))-r(:,pairs(:,1))).^2; % nHH x 9
Xd=[dvec, 2*ones(9,1)];
S=(Xd\V')'; % nHH x 2: [s_u^2, s_e^2] for each household
annualInnovation=(r(:,7)-r(:,1)).^2/6; % CS Table 1 column (1): (r_1987-r_1981)^2/6

%% Group means (Carroll-Samwick groups), then the GP2002 Table I groups
TableI=struct();
TableI.CS.occupationNames={'Professional and technical','Managers (not self-employed)','Self-employed managers','Clerical and sales','Craftsmen','Operatives and laborers','Farmers and farm laborers','Service workers'};
TableI.CS.educationNames={'0-8 grades','9-12 grades','High school diploma','Some college, no degree','College degree','Some advanced education'};
TableI.CS.full=[mean(annualInnovation), mean(S(:,1)), mean(S(:,2)), std(annualInnovation)/sqrt(nHH), std(S(:,1))/sqrt(nHH), std(S(:,2))/sqrt(nHH), nHH];
TableI.CS.occupation=nan(8,7);
for oo=1:8
    gg=(occ==oo); nG=sum(gg);
    TableI.CS.occupation(oo,:)=[mean(annualInnovation(gg)), mean(S(gg,1)), mean(S(gg,2)), std(annualInnovation(gg))/sqrt(nG), std(S(gg,1))/sqrt(nG), std(S(gg,2))/sqrt(nG), nG];
end
TableI.CS.education=nan(6,7);
for ee=1:6
    gg=(educ==ee); nG=sum(gg);
    TableI.CS.education(ee,:)=[mean(annualInnovation(gg)), mean(S(gg,1)), mean(S(gg,2)), std(annualInnovation(gg))/sqrt(nG), std(S(gg,1))/sqrt(nG), std(S(gg,2))/sqrt(nG), nG];
end
TableI.CS.columns={'annual innovation','permanent','transitory','se annual innovation','se permanent','se transitory','households'};

% GP2002 Table I groups: Total (full sample); occupations: Managerial and Prof. Specialty = CS professional + managers
% (not self-employed); Tech., Sales, and Admin. Support = CS clerical and sales; Precision Prod., Craft, and Repair = CS
% craftsmen; Operators and Laborers = CS operatives and laborers; education: Some High School = CS 9-12 grades, High
% School Degree, Some College, College Graduate, Graduate School = CS high school diploma, some college, college degree,
% some advanced education
TableI.groupNames={'Total','Managerial and Prof. Specialty','Tech., Sales, and Admin. Support','Precision Prod., Craft, and Repair','Operators and Laborers','Some High School','High School Degree','Some College','College Graduate','Graduate School'};
GPgroups={true(nHH,1), (occ==1 | occ==2), (occ==4), (occ==5), (occ==6), (educ==2), (educ==3), (educ==4), (educ==5), (educ==6)};
TableI.permanent=nan(10,1); TableI.transitory=nan(10,1);
TableI.se_permanent=nan(10,1); TableI.se_transitory=nan(10,1);
TableI.households=nan(10,1);
for gg=1:10
    thisgroup=GPgroups{gg}; nG=sum(thisgroup);
    TableI.permanent(gg)=mean(S(thisgroup,1));
    TableI.transitory(gg)=mean(S(thisgroup,2));
    TableI.se_permanent(gg)=std(S(thisgroup,1))/sqrt(nG);
    TableI.se_transitory(gg)=std(S(thisgroup,2))/sqrt(nG);
    TableI.households(gg)=nG;
end

end
