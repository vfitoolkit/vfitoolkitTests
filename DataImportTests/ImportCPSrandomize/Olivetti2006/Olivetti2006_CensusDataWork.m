% COPY (test bank) of the Census data work in Olivetti2006.m doPart(4) (lines 676-725 of the original).
% Differences from the original: reads the extract from censusJob with censusOptions (options.datatype), and
% saves to ./SavedOutput/Olivetti2006_Census_<datatype>.mat. Never edit the original replication.

CensusData=ImportCPSdata(censusJob,censusOptions);

year=CensusData.YEAR.value;
sex=CensusData.SEX.value; % 1 male, 2 female
age=CensusData.AGE.value;
marst=CensusData.MARST.value; % 1 married spouse present, 6 never married
nchlt5=CensusData.NCHLT5.value;
perwt=CensusData.PERWT.value;
hrswork1=CensusData.HRSWORK1.value; % exact hours last week, 1990 (0 = N/A)
hrswork2=CensusData.HRSWORK2.value; % intervalled hours last week (0 = N/A)
clear CensusData

% Hours in each HRSWORK2 interval: the 1990 mean exact hours within the interval
intervalhours=zeros(1,8);
for ii=1:8
    sel=(year==1990) & (hrswork2==ii) & (hrswork1>0);
    intervalhours(ii)=sum(hrswork1(sel).*perwt(sel))/sum(perwt(sel));
end
fprintf('\nCensus: hours given to the 1970 intervals of hours worked last week (1990 mean exact hours in each interval) \n')
intervalnames={'1-14','15-29','30-34','35-39','40','41-48','49-59','60+'};
for ii=1:8
    fprintf('  %6s hours: %6.2f \n',intervalnames{ii},intervalhours(ii))
end
hours=zeros(size(year));
hours(year==1990)=hrswork1(year==1990);
for ii=1:8
    hours(year==1970 & hrswork2==ii)=intervalhours(ii);
end

% Profiles: rows age groups, columns 1970 and 1990
Census.agegroups=[15,24; 25,34; 35,44; 45,54; 55,64];
Census.agelabels={'15-24','25-34','35-44','45-54','55-64'};
Census.groupnames={'married mothers','married women','single women','married men'};
groupsel={(sex==2)&(marst==1)&(nchlt5>=1), (sex==2)&(marst==1), (sex==2)&(marst==6), (sex==1)&(marst==1)};
Census.hours=zeros(size(Census.agegroups,1),2,4); % age group, year, group
Census.N=zeros(size(Census.agegroups,1),2,4); % unweighted counts
censusyears=[1970,1990];
for gg=1:4
    for yy=1:2
        for aa=1:size(Census.agegroups,1)
            sel=groupsel{gg} & (year==censusyears(yy)) & (age>=Census.agegroups(aa,1)) & (age<=Census.agegroups(aa,2));
            Census.hours(aa,yy,gg)=sum(hours(sel).*perwt(sel))/sum(perwt(sel));
            Census.N(aa,yy,gg)=sum(sel);
        end
    end
end
Census.intervalhours=intervalhours;
clear year sex age marst nchlt5 perwt hrswork1 hrswork2 hours groupsel
save(['./SavedOutput/Olivetti2006_Census_',censusOptions.datatype,'.mat'],'Census')
