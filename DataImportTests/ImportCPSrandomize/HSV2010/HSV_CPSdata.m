% HSV_CPSdata: script called by HeathcoteStoreslettenViolante2010.m, doPart(1).
% CPS data for HSV (2010): the sample of married couples and the time series of cross-sectional moments.
% Reads cpsdataload from the driver. Writes ./SavedOutput/HSV_CPSdata.mat with CPSmoments and CPSsamplecounts.
%
% Source: IPUMS CPS, Annual Social and Economic Supplement (March), survey years 1968-2006. Income, weeks and hours
% questions are retrospective, so survey year Y reports income year Y-1; every series here is indexed by INCOME year
% (1967-2005), as in HSV and in the Heathcote-Perri-Violante (2010) programs (their true_year).
% HSV used the Unicon CPS files; IPUMS CPS is the same March CPS.
%
% Definitions (HSV Appendix A1; HPV2010 CPS programs where HSV is silent):
%   earnings = wage and salary income (INCWAGE). Households with any self-employment income are dropped, so no
%              labor share of self-employment income is needed.
%   hours    = weeks worked last year x hours worked last week (AHRSWORKT). Weeks: WKSWORK1 from 1976; before 1976
%              only the intervals WKSWORK2 exist, and each interval is given the weighted mean of WKSWORK1 within that
%              interval in survey years 1976-1980 (Unicon did this with "a few years after 1975"; HSV App. A1).
%   wage     = earnings/hours.
%   top-codes: top-coded earnings are multiplied by 1.5 in survey years up to 1995; none after (from survey year 1996
%              the CPS replaces top-coded values by group means) (HSV App. A1, following Katz and Autor 1999).
%              Top-coded = equal to that year's maximum: INCWAGE before 1988; from 1988 INCWAGE is the sum of
%              earnings on the longest job (INCLONGJ, when it is a wage job) and on other jobs (OINCWAGE), each
%              top-coded separately. The detected thresholds are printed for checking.
%   sample   = married couples (spouse present, IPUMS SPLOC links husband and wife) with (HSV Table A1):
%              valid weight, age and education; husband aged 25-59; husband works >= 260 hours; husband's wage >=
%              half the federal minimum wage; wife's wage >= half the minimum wage if she works (hours>0); neither
%              spouse has self-employment income (business or farm).
%   participation: hours >= 260 (a quarter of part-time work; HSV footnote 7). Variances of log hours and wages,
%              and the wage-hours correlations, are over participants.
%   college  = 4 years of college or more (IPUMS EDUC >= 110), as HPV (16+ years of schooling).
%   weights  = ASECWT (person weight); household statistics use the husband's weight (HPV use the head's).

%% Get the microdata
cpsVarList={'YEAR','SERIAL','PERNUM','ASECWT','AGE','SEX','SPLOC','EDUC','INCWAGE','INCBUS','INCFARM','INCLONGJ','OINCWAGE','SRCEARN','WKSWORK1','WKSWORK2','AHRSWORKT','UHRSWORKLY'};
% TEST BANK COPY: reads the extract cpsJob with cpsOptions (options.datatype), instead of the block below; saves
% with a _<datatype> suffix. Never edit the original.
CPSdata=ImportCPSdata(cpsJob,cpsOptions);
if 0 % the original's import, kept for reference
    % Paste your own IPUMS API key here (a free key from https://account.ipums.org/api_keys, after registering for
    % IPUMS CPS); delete it again before sharing the code. Or set the environment variable IPUMS_API_KEY.
    ipums_api_key='';
    if isempty(ipums_api_key)
        ipums_api_key=getenv('IPUMS_API_KEY');
    end
    if isempty(ipums_api_key)
        error('HSV_CPSdata: cpsdataload=2 pulls the CPS from IPUMS and needs an IPUMS API key: put it on the line ipums_api_key=''''; in HSV_CPSdata.m, or set the environment variable IPUMS_API_KEY. Or set cpsdataload=1 to parse the extract already in ./Data/CPS.')
    end
    CPSdata=getIPUMSdata(ipums_api_key,'cps',cpsVarList,1968,2006,'asec',1,'./Data/CPS','HSV2010_CPS');
    clear ipums_api_key
    % (original: elseif cpsdataload==1, CPSdata=ImportCPSdata('./Data/CPS/HSV2010_CPS');)
end

surveyyear=CPSdata.YEAR.value;
serial=CPSdata.SERIAL.value;
pernum=CPSdata.PERNUM.value;
wgt=CPSdata.ASECWT.value;
age=CPSdata.AGE.value;
sex=CPSdata.SEX.value; % 1 male, 2 female
sploc=CPSdata.SPLOC.value; % PERNUM of the spouse in the household, 0 if no spouse present
educ=CPSdata.EDUC.value; % 001 NIU, 999 missing; 110 = 4 years of college, 111 = bachelor's degree, 120+ more
incwage=CPSdata.INCWAGE.value; % 99999999 NIU
incbus=CPSdata.INCBUS.value; % 99999999 NIU
incfarm=CPSdata.INCFARM.value; % 99999999 NIU
inclongj=CPSdata.INCLONGJ.value; % from 1988; 99999999 NIU
oincwage=CPSdata.OINCWAGE.value; % from 1988; 99999999 NIU
srcearn=CPSdata.SRCEARN.value; % from 1988; source of earnings on the longest job, 1 = wage and salary
wkswork1=CPSdata.WKSWORK1.value; % from 1976; weeks worked last year, 0 = none
wkswork2=CPSdata.WKSWORK2.value; % intervals: 1:1-13, 2:14-26, 3:27-39, 4:40-47, 5:48-49, 6:50-52 (0 NIU)
ahrsworkt=CPSdata.AHRSWORKT.value; % hours worked last week, 999 NIU
uhrsworkly=CPSdata.UHRSWORKLY.value; % from 1976; usual hours worked per week last year, 999 NIU
clear CPSdata

incomeyear=surveyyear-1;
CPSmoments.years=(1967:2005)';
nyears=length(CPSmoments.years);
fprintf('\nCPS: %i person records, survey years %i-%i (income years %i-%i) \n',length(surveyyear),min(surveyyear),max(surveyyear),min(incomeyear),max(incomeyear))

% Not in universe (did not work, or under age) means zero; variables not in a year's sample come back blank (NaN)
incwage(incwage==99999999 | isnan(incwage))=0;
incbus(incbus==99999999 | isnan(incbus))=0;
incfarm(incfarm==99999999 | isnan(incfarm))=0;
inclongj(inclongj==99999999 | isnan(inclongj))=0;
oincwage(oincwage==99999999 | isnan(oincwage))=0;
srcearn(isnan(srcearn))=0;
ahrsworkt(ahrsworkt==999 | isnan(ahrsworkt))=0;

%% Weeks worked
% Survey years 1968-1975 only have intervals; give each interval the weighted mean of the exact weeks within it in
% survey years 1976-1980
intervalweeks=zeros(1,6);
for ii=1:6
    sel=(surveyyear>=1976 & surveyyear<=1980) & (wkswork2==ii) & (wkswork1>0) & (wgt>0);
    intervalweeks(ii)=sum(wkswork1(sel).*wgt(sel))/sum(wgt(sel));
end
fprintf('\nCPS: weeks given to the WKSWORK2 intervals before survey year 1976 (weighted mean WKSWORK1 in 1976-1980) \n')
intervalnames={'1-13','14-26','27-39','40-47','48-49','50-52'};
for ii=1:6
    fprintf('  %5s weeks: %6.2f \n',intervalnames{ii},intervalweeks(ii))
end
weeks=zeros(size(surveyyear));
weeks(surveyyear>=1976)=wkswork1(surveyyear>=1976);
weeks(isnan(weeks))=0;
for ii=1:6
    weeks(surveyyear<1976 & wkswork2==ii)=intervalweeks(ii);
end
hours=weeks.*ahrsworkt; % annual hours: weeks last year x hours last week
% Alternative (HSV footnote 30, from survey year 1976): weeks last year x usual weekly hours last year
uhrsworkly(uhrsworkly==999)=0;
hours_usual=nan(size(surveyyear));
hours_usual(surveyyear>=1976)=weeks(surveyyear>=1976).*uhrsworkly(surveyyear>=1976);
zerolastweek=(weeks>0) & (ahrsworkt==0); % worked last year, but zero hours last week (so zero annual hours in the baseline)
clear wkswork1 wkswork2 ahrsworkt uhrsworkly

%% Top-codes: multiply top-coded earnings by 1.5, survey years up to 1995
earnings=incwage;
fprintf('\nCPS: top-coded earnings (value = that year''s maximum), multiplied by 1.5 \n')
fprintf('  survey year | INCWAGE threshold, count | INCLONGJ (wage job) threshold, count | OINCWAGE threshold, count \n')
for yy=1968:1995
    if yy<1988
        sel=(surveyyear==yy);
        topval=max(incwage(sel));
        top=sel & (incwage==topval);
        earnings(top)=1.5*incwage(top);
        fprintf('  %i | %9.0f %6i | \n',yy,topval,sum(top))
    else
        sel=(surveyyear==yy);
        topval_l=max(inclongj(sel & srcearn==1));
        top_l=sel & (srcearn==1) & (inclongj==topval_l);
        topval_o=max(oincwage(sel));
        top_o=sel & (oincwage==topval_o) & (oincwage>0);
        earnings(top_l)=earnings(top_l)+0.5*inclongj(top_l);
        earnings(top_o)=earnings(top_o)+0.5*oincwage(top_o);
        fprintf('  %i | | %9.0f %6i | %9.0f %6i \n',yy,topval_l,sum(top_l),topval_o,sum(top_o))
    end
end
clear inclongj oincwage srcearn incwage

%% Federal minimum wage (nominal, annual average), by income year
MinWage=getFredData('FEDMINNFRWG','1967-01-01','2005-12-31','lin','a','avg');
mw_dv=datevec(MinWage.Dates);
minwage_year=mw_dv(:,1);
minwage_value=MinWage.Data;
clear MinWage mw_dv
minwage=nan(size(incomeyear));
for tt=1:length(minwage_year)
    minwage(incomeyear==minwage_year(tt))=minwage_value(tt);
end

%% College completion, all persons (not just the couples sample), by sex and income year
% Fig 1C: fraction of 25-29 year-olds with a college degree; initial steady state target: fraction of 25-54 year-olds
% in 1967; final steady state target: fraction of 25 year-olds in 2002 (HSV footnote 21).
college=(educ>=110 & educ~=999);
valideduc=(educ>1 & educ~=999);
CPSmoments.collegeshare2529_m=nan(nyears,1); CPSmoments.collegeshare2529_f=nan(nyears,1);
CPSmoments.collegeshare2554_m=nan(nyears,1); CPSmoments.collegeshare2554_f=nan(nyears,1);
CPSmoments.collegeshare25_m=nan(nyears,1); CPSmoments.collegeshare25_f=nan(nyears,1);
for tt=1:nyears
    for gg=1:2
        sel=(incomeyear==CPSmoments.years(tt)) & (sex==gg) & valideduc & (wgt>0);
        sel2529=sel & (age>=25 & age<=29);
        sel2554=sel & (age>=25 & age<=54);
        sel25=sel & (age==25);
        share2529=sum(wgt(sel2529).*college(sel2529))/sum(wgt(sel2529));
        share2554=sum(wgt(sel2554).*college(sel2554))/sum(wgt(sel2554));
        share25=sum(wgt(sel25).*college(sel25))/sum(wgt(sel25));
        if gg==1
            CPSmoments.collegeshare2529_m(tt)=share2529; CPSmoments.collegeshare2554_m(tt)=share2554; CPSmoments.collegeshare25_m(tt)=share25;
        else
            CPSmoments.collegeshare2529_f(tt)=share2529; CPSmoments.collegeshare2554_f(tt)=share2554; CPSmoments.collegeshare25_f(tt)=share25;
        end
    end
end

%% Couples: link each husband to his wife
% person key: survey year, household (SERIAL < 10^6 in the ASEC) and person number (PERNUM < 1000)
personkey=surveyyear*1e9+serial*1e3+pernum;
husband=find(sex==1 & sploc>0);
[wifefound,wifeloc]=ismember(surveyyear(husband)*1e9+serial(husband)*1e3+sploc(husband),personkey);
husband=husband(wifefound);
wife=wifeloc(wifefound);
keep=(sex(wife)==2); % opposite-sex couples
husband=husband(keep);
wife=wife(keep);
clear personkey wifefound wifeloc keep serial pernum sploc

% Couple-level arrays (h = husband, w = wife)
c_year=incomeyear(husband);
c_minwage=minwage(husband);
c_wgt_h=wgt(husband); c_wgt_w=wgt(wife);
c_age_h=age(husband); c_age_w=age(wife);
c_educ_h=educ(husband); c_educ_w=educ(wife);
c_coll_h=college(husband); c_coll_w=college(wife);
c_earn_h=earnings(husband); c_earn_w=earnings(wife);
c_hrs_h=hours(husband); c_hrs_w=hours(wife);
c_selfemp_h=(incbus(husband)~=0 | incfarm(husband)~=0);
c_selfemp_w=(incbus(wife)~=0 | incfarm(wife)~=0);
c_hrsu_h=hours_usual(husband); c_hrsu_w=hours_usual(wife);
c_zlw_h=zerolastweek(husband); c_zlw_w=zerolastweek(wife);
clear surveyyear incomeyear wgt age sex educ college valideduc earnings hours hours_usual zerolastweek incbus incfarm minwage husband wife

c_wage_h=nan(size(c_year)); c_wage_h(c_hrs_h>0)=c_earn_h(c_hrs_h>0)./c_hrs_h(c_hrs_h>0);
c_wage_w=nan(size(c_year)); c_wage_w(c_hrs_w>0)=c_earn_w(c_hrs_w>0)./c_hrs_w(c_hrs_w>0);

%% Sample selection (HSV Table A1), counts of couple-years after each step
stepnames={'Married couples (spouse present)','Valid weights, age, education','Age of husband 25-59','Hours worked of husband >= 260', ...
    'Wage of husband >= half min. wage','Wage of wife >= half min. wage (if she works)','Husband has no self-employment income','Wife has no self-employment income'};
insample=true(size(c_year));
CPSsamplecounts=zeros(length(stepnames),1);
CPSsamplecounts(1)=sum(insample);
insample=insample & (c_wgt_h>0) & (c_wgt_w>0) & ~isnan(c_age_h) & ~isnan(c_age_w) & (c_educ_h>1 & c_educ_h~=999) & (c_educ_w>1 & c_educ_w~=999);
CPSsamplecounts(2)=sum(insample);
insample=insample & (c_age_h>=25 & c_age_h<=59);
CPSsamplecounts(3)=sum(insample);
insample=insample & (c_hrs_h>=260);
CPSsamplecounts(4)=sum(insample);
insample=insample & (c_wage_h>=0.5*c_minwage);
CPSsamplecounts(5)=sum(insample);
insample=insample & ((c_hrs_w==0) | (c_wage_w>=0.5*c_minwage));
CPSsamplecounts(6)=sum(insample);
insample=insample & ~c_selfemp_h;
CPSsamplecounts(7)=sum(insample);
insample=insample & ~c_selfemp_w;
CPSsamplecounts(8)=sum(insample);
fprintf('\nCPS sample selection (couple-years, income years 1967-2005), compare HSV Table A1 \n')
for ss=1:length(stepnames)
    if ss==1
        fprintf('  %-48s  dropped %8s  remain %9i \n',stepnames{ss},'-',CPSsamplecounts(ss))
    else
        fprintf('  %-48s  dropped %8i  remain %9i \n',stepnames{ss},CPSsamplecounts(ss-1)-CPSsamplecounts(ss),CPSsamplecounts(ss))
    end
end

%% Moments, by income year
% Individual moments use each spouse's own weight; household moments the husband's weight.
CPSmoments.meanhours_m=nan(nyears,1); CPSmoments.meanhours_f=nan(nyears,1); % mean annual hours, nonparticipants included (zeros)
CPSmoments.hoursratio_fm=nan(nyears,1); % ratio of female to male mean hours (Fig 2A, 4A)
CPSmoments.participation_f=nan(nyears,1); % fraction of wives with hours >= 260
CPSmoments.varloghours_m=nan(nyears,1); CPSmoments.varloghours_f=nan(nyears,1); % participants (Fig 2B, 4B-C)
CPSmoments.varlogwage_m=nan(nyears,1); CPSmoments.varlogwage_f=nan(nyears,1); % participants (Fig 1A)
CPSmoments.corrwagehours_m=nan(nyears,1); CPSmoments.corrwagehours_f=nan(nyears,1); % corr(log wage, log hours), participants (Fig 2C, 5A-B)
CPSmoments.varlogearnings_m=nan(nyears,1); CPSmoments.varlogearnings_f=nan(nyears,1); % participants
CPSmoments.varloghhearnings=nan(nyears,1); % household (husband + wife) earnings (Fig 2D, 6A)
CPSmoments.collegeprem_m=nan(nyears,1); CPSmoments.collegeprem_f=nan(nyears,1); % mean wage college / mean wage non-college, participants (Fig 1B)
CPSmoments.genderratio_FT=nan(nyears,1); % mean wage of full-time (>=2000 hours) wives / of full-time husbands (Fig 1D)
CPSmoments.ncouples=nan(nyears,1);
for tt=1:nyears
    sel=insample & (c_year==CPSmoments.years(tt));
    CPSmoments.ncouples(tt)=sum(sel);
    % Hours, nonparticipants included
    w_h=c_wgt_h(sel); w_w=c_wgt_w(sel);
    CPSmoments.meanhours_m(tt)=sum(w_h.*c_hrs_h(sel))/sum(w_h);
    CPSmoments.meanhours_f(tt)=sum(w_w.*c_hrs_w(sel))/sum(w_w);
    CPSmoments.hoursratio_fm(tt)=CPSmoments.meanhours_f(tt)/CPSmoments.meanhours_m(tt);
    CPSmoments.participation_f(tt)=sum(w_w.*(c_hrs_w(sel)>=260))/sum(w_w);
    % Household earnings
    x=log(c_earn_h(sel)+c_earn_w(sel));
    m=sum(w_h.*x)/sum(w_h);
    CPSmoments.varloghhearnings(tt)=sum(w_h.*(x-m).^2)/sum(w_h);
    % Individual moments over participants
    for gg=1:2
        if gg==1
            selp=sel & (c_hrs_h>=260);
            w=c_wgt_h(selp); lw=log(c_wage_h(selp)); lh=log(c_hrs_h(selp)); le=log(c_earn_h(selp)); coll=c_coll_h(selp); wage=c_wage_h(selp);
        else
            selp=sel & (c_hrs_w>=260);
            w=c_wgt_w(selp); lw=log(c_wage_w(selp)); lh=log(c_hrs_w(selp)); le=log(c_earn_w(selp)); coll=c_coll_w(selp); wage=c_wage_w(selp);
        end
        mlw=sum(w.*lw)/sum(w); mlh=sum(w.*lh)/sum(w); mle=sum(w.*le)/sum(w);
        vlw=sum(w.*(lw-mlw).^2)/sum(w);
        vlh=sum(w.*(lh-mlh).^2)/sum(w);
        vle=sum(w.*(le-mle).^2)/sum(w);
        corrwh=(sum(w.*(lw-mlw).*(lh-mlh))/sum(w))/sqrt(vlw*vlh);
        prem=(sum(w(coll).*wage(coll))/sum(w(coll)))/(sum(w(~coll).*wage(~coll))/sum(w(~coll)));
        if gg==1
            CPSmoments.varlogwage_m(tt)=vlw; CPSmoments.varloghours_m(tt)=vlh; CPSmoments.varlogearnings_m(tt)=vle;
            CPSmoments.corrwagehours_m(tt)=corrwh; CPSmoments.collegeprem_m(tt)=prem;
        else
            CPSmoments.varlogwage_f(tt)=vlw; CPSmoments.varloghours_f(tt)=vlh; CPSmoments.varlogearnings_f(tt)=vle;
            CPSmoments.corrwagehours_f(tt)=corrwh; CPSmoments.collegeprem_f(tt)=prem;
        end
    end
    % Gender wage ratio, full-time workers
    selft_h=sel & (c_hrs_h>=2000);
    selft_w=sel & (c_hrs_w>=2000);
    CPSmoments.genderratio_FT(tt)=(sum(c_wgt_w(selft_w).*c_wage_w(selft_w))/sum(c_wgt_w(selft_w)))/(sum(c_wgt_h(selft_h).*c_wage_h(selft_h))/sum(c_wgt_h(selft_h)));
end

%% Alternative hours: usual weekly hours last year (from income year 1975), same sample of couples
% HSV footnote 30 computed the hours moments both ways after 1976. Also the share of each spouse who worked last year
% but zero hours last week (zero annual hours in the baseline).
CPSmoments.zerolastweek_m=nan(nyears,1); CPSmoments.zerolastweek_f=nan(nyears,1);
CPSmoments.usual_meanhours_m=nan(nyears,1); CPSmoments.usual_meanhours_f=nan(nyears,1); CPSmoments.usual_hoursratio_fm=nan(nyears,1);
CPSmoments.usual_participation_f=nan(nyears,1);
CPSmoments.usual_varloghours_m=nan(nyears,1); CPSmoments.usual_varloghours_f=nan(nyears,1);
CPSmoments.usual_corrwagehours_m=nan(nyears,1); CPSmoments.usual_corrwagehours_f=nan(nyears,1);
CPSmoments.usual_genderratio_FT=nan(nyears,1);
for tt=1:nyears
    sel=insample & (c_year==CPSmoments.years(tt));
    w_h=c_wgt_h(sel); w_w=c_wgt_w(sel);
    CPSmoments.zerolastweek_m(tt)=sum(w_h.*c_zlw_h(sel))/sum(w_h);
    CPSmoments.zerolastweek_f(tt)=sum(w_w.*c_zlw_w(sel))/sum(w_w);
    if CPSmoments.years(tt)>=1975 % survey year 1976 on
        CPSmoments.usual_meanhours_m(tt)=sum(w_h.*c_hrsu_h(sel))/sum(w_h);
        CPSmoments.usual_meanhours_f(tt)=sum(w_w.*c_hrsu_w(sel))/sum(w_w);
        CPSmoments.usual_hoursratio_fm(tt)=CPSmoments.usual_meanhours_f(tt)/CPSmoments.usual_meanhours_m(tt);
        CPSmoments.usual_participation_f(tt)=sum(w_w.*(c_hrsu_w(sel)>=260))/sum(w_w);
        for gg=1:2
            % participants by usual hours, with the baseline wage rule (wage >= half the minimum wage) on the usual-hours wage
            if gg==1
                selp=sel & (c_hrsu_h>=260) & (c_earn_h./c_hrsu_h>=0.5*c_minwage);
                w=c_wgt_h(selp); lh=log(c_hrsu_h(selp)); lw=log(c_earn_h(selp)./c_hrsu_h(selp));
            else
                selp=sel & (c_hrsu_w>=260) & (c_earn_w./c_hrsu_w>=0.5*c_minwage);
                w=c_wgt_w(selp); lh=log(c_hrsu_w(selp)); lw=log(c_earn_w(selp)./c_hrsu_w(selp));
            end
            mlw=sum(w.*lw)/sum(w); mlh=sum(w.*lh)/sum(w);
            vlw=sum(w.*(lw-mlw).^2)/sum(w);
            vlh=sum(w.*(lh-mlh).^2)/sum(w);
            corrwh=(sum(w.*(lw-mlw).*(lh-mlh))/sum(w))/sqrt(vlw*vlh);
            if gg==1
                CPSmoments.usual_varloghours_m(tt)=vlh; CPSmoments.usual_corrwagehours_m(tt)=corrwh;
            else
                CPSmoments.usual_varloghours_f(tt)=vlh; CPSmoments.usual_corrwagehours_f(tt)=corrwh;
            end
        end
        selft_h=sel & (c_hrsu_h>=2000) & (c_earn_h./c_hrsu_h>=0.5*c_minwage);
        selft_w=sel & (c_hrsu_w>=2000) & (c_earn_w./c_hrsu_w>=0.5*c_minwage);
        CPSmoments.usual_genderratio_FT(tt)=(sum(c_wgt_w(selft_w).*c_earn_w(selft_w)./c_hrsu_w(selft_w))/sum(c_wgt_w(selft_w)))/(sum(c_wgt_h(selft_h).*c_earn_h(selft_h)./c_hrsu_h(selft_h))/sum(c_wgt_h(selft_h)));
    end
end

%% Print
fprintf('\nCPS moments by income year (married couples sample; hours as a fraction of 5475 = 15x365, HSV Sec IV) \n')
fprintf(' year couples  hrs_m  hrs_f  f/m   part_f vlhrs_m vlhrs_f vlwage_m vlwage_f corr_m  corr_f  vlhhearn colprem_m colprem_f gender_FT \n')
for tt=1:nyears
    fprintf(' %i %7i  %5.3f  %5.3f  %5.3f %5.3f  %6.4f  %6.4f  %6.4f   %6.4f   %6.3f  %6.3f  %6.4f   %6.3f    %6.3f    %6.3f \n', ...
        CPSmoments.years(tt),CPSmoments.ncouples(tt),CPSmoments.meanhours_m(tt)/5475,CPSmoments.meanhours_f(tt)/5475,CPSmoments.hoursratio_fm(tt),CPSmoments.participation_f(tt), ...
        CPSmoments.varloghours_m(tt),CPSmoments.varloghours_f(tt),CPSmoments.varlogwage_m(tt),CPSmoments.varlogwage_f(tt), ...
        CPSmoments.corrwagehours_m(tt),CPSmoments.corrwagehours_f(tt),CPSmoments.varloghhearnings(tt),CPSmoments.collegeprem_m(tt),CPSmoments.collegeprem_f(tt),CPSmoments.genderratio_FT(tt))
end
fprintf('\nCPS hours with usual weekly hours (from income year 1975), same couples; zlw = share who worked last year but zero hours last week \n')
fprintf(' year  zlw_m  zlw_f   hrs_m  hrs_f  f/m    part_f vlhrs_m vlhrs_f corr_m  corr_f  gender_FT \n')
for tt=1:nyears
    fprintf(' %i  %5.3f  %5.3f   %5.3f  %5.3f  %5.3f  %5.3f  %6.4f  %6.4f  %6.3f  %6.3f  %6.3f \n',CPSmoments.years(tt), ...
        CPSmoments.zerolastweek_m(tt),CPSmoments.zerolastweek_f(tt),CPSmoments.usual_meanhours_m(tt)/5475,CPSmoments.usual_meanhours_f(tt)/5475, ...
        CPSmoments.usual_hoursratio_fm(tt),CPSmoments.usual_participation_f(tt),CPSmoments.usual_varloghours_m(tt),CPSmoments.usual_varloghours_f(tt), ...
        CPSmoments.usual_corrwagehours_m(tt),CPSmoments.usual_corrwagehours_f(tt),CPSmoments.usual_genderratio_FT(tt))
end

fprintf('\nCPS college completion by income year (all persons): ages 25-29 (Fig 1C), 25-54, age 25 \n')
fprintf(' year  25-29_m 25-29_f  25-54_m 25-54_f  25_m   25_f \n')
for tt=1:nyears
    fprintf(' %i  %6.3f  %6.3f   %6.3f  %6.3f  %6.3f %6.3f \n',CPSmoments.years(tt),CPSmoments.collegeshare2529_m(tt),CPSmoments.collegeshare2529_f(tt), ...
        CPSmoments.collegeshare2554_m(tt),CPSmoments.collegeshare2554_f(tt),CPSmoments.collegeshare25_m(tt),CPSmoments.collegeshare25_f(tt))
end
fprintf('HSV footnote 21 targets: 25-54 in 1967: men 0.153, women 0.085; age 25 in 2002: men 0.256, women 0.317 \n')
fprintf('Here: 25-54 in 1967: men %5.3f, women %5.3f; age 25 in 2002: men %5.3f, women %5.3f \n', ...
    CPSmoments.collegeshare2554_m(CPSmoments.years==1967),CPSmoments.collegeshare2554_f(CPSmoments.years==1967), ...
    CPSmoments.collegeshare25_m(CPSmoments.years==2002),CPSmoments.collegeshare25_f(CPSmoments.years==2002))

save(['./SavedOutput/HSV_CPSdata_',cpsOptions.datatype,'.mat'],'CPSmoments','CPSsamplecounts','intervalweeks')

clear c_* insample sel selp selft_h selft_w w_h w_w w lw lh le coll wage x m mlw mlh mle vlw vlh vle corrwh prem tt gg ss ii yy top top_l top_o topval topval_l topval_o intervalnames stepnames minwage_year minwage_value
