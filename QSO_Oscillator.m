function QSO_Oscillator(BroadLine)
%
%   This code produces the velocity--reddening correlation catalogue
%   supplementing the work in Becsy, B., Raffai, P., Haiman, Z., Budai, A., 
%   & Frei, Z., "Statistical evidence for massive black hole recoils in 
%   active galactic nuclei".
%
%   QSO_Oscillator(BroadLine) reads the SDSS DR16 / Wu & Shen line-property
%   data given in ASCII file 'dr16q_prop_May16_2023_Filt12_dgmr_dgmi.txt',
%   applies spectral-quality and velocity cuts, computes the line-of-sight 
%   velocity offset between a selected broad-line tracer and a 
%   noise-weighted narrow-line systemic redshift, and writes the filtered 
%   data used for the correlation test.
%
%   INPUT
%   -----
%   BroadLine : integer scalar in the range 1--8
%       Selects the line whose redshift is treated as z_B in the velocity
%       offset calculation. The options are:
%           1  HBeta_broad   (main analysis broad-line tracer)
%           2  OIII_5007     (narrow-line null/consistency test)
%           3  CaII_3934     (narrow-line null/consistency test)
%           4  OII_3728      (narrow-line null/consistency test)
%           5  MgII
%           6  CIII
%           7  CIV
%           8  SiIV
%
%   REQUIRED INPUT TABLE FORMAT
%   ---------------------------
%   The column layout must match columns.txt supplied with the repository.
%   In particular, the script uses the following columns:
%       1--3      PLATE, MJD, FIBERID
%       4--5      catalogue systemic redshift Z_SYS and uncertainty
%       6--53     six fitted quantities for each emission line
%       54--101   uncertainties on the six fitted quantities
%       102--115  line-complex fit statistics
%       116--117  LOGMBH and LOGMBH_ERR
%       118--125  line-specific calibrated systemic redshifts
%       126--133  line-specific calibrated redshift uncertainties
%       136--137  DGMI and DGMI_ERR, where DGMI = Delta(g-i)
%
%   SCIENTIFIC CONTEXT
%   ------------------
%   The code implements the analysis described in the accompanying paper,
%   which searches for a population-level signature of recoiling massive
%   black holes in AGN. The key observable is the correlation between
%   Delta(g-i), used as a dust-reddening proxy, and |Delta v|, where
%
%       Delta v = c * (z_B - z_N) / (1 + z_N).
%
%   For the main analysis z_B is the broad HBeta redshift. The narrow-line
%   redshift z_N is the inverse-variance weighted mean of the available and
%   quality-passing [O III] 5007, Ca II 3934, and [O II] 3728 redshifts.
%
%   OUTPUT
%   ------
%   The script writes '<BroadLineName>_corr_data.txt'. Its columns are:
%       1--3    PLATE, MJD, FIBERID
%       4--5    selected-line z_B and z_B uncertainty
%       6--8    narrow-line redshifts: [O III], Ca II, [O II]
%       9--11   narrow-line redshift uncertainties
%       12      Delta v [km/s]
%       13      propagated Delta v uncertainty [km/s]
%       14--15  Delta(g-i) and its uncertainty
%       16      selected-line FWHM [km/s]
%       17--18  LOGMBH and LOGMBH_ERR
%
%   NOTE ON DATA AVAILABILITY
%   -------------------------
%   The large ASCII catalogue is not distributed by this script. Users must
%   place the input file in the MATLAB working directory.
%
%   CONTACTS
%   -------------------------
%   Bence Becsy <b.becsy_at_bham.ac.uk>
%   Peter Raffai <peter.raffai_at_ttk.elte.hu>
%

% Defining broad line
if(BroadLine==1)
    BroadLineName='HBeta_broad';
elseif(BroadLine==2)
    BroadLineName='OIII_5007';
elseif(BroadLine==3)
    BroadLineName='CaII_3934';
elseif(BroadLine==4)
    BroadLineName='OII_3728';
elseif(BroadLine==5)
    BroadLineName='MgII';
elseif(BroadLine==6)
    BroadLineName='CIII';
elseif(BroadLine==7)
    BroadLineName='CIV';
elseif(BroadLine==8)
    BroadLineName='SiIV';
else
    error('BroadLine must be an integer between 1 and 8.');
end

% Loading data
disp('Loading data from dr16q_prop_May16_2023_Filt12_dgmr_dgmi.txt');
Data=load('dr16q_prop_May16_2023_Filt12_dgmr_dgmi.txt');

% These objects are assumed to have been removed before this file was
% created: missing Delta(g-i), Z_SYS = -1, and Z_SYS = -2 entries. 
% Display message on screen
disp('Pre-filtered before this script: 2657 QSOs (1001 missing DGMI, 1515 with Z_SYS_ERR=-1, 141 with Z_SYS_ERR=-2).');
Filtered=1001+1515+141;

% Display message on screen
DataLengthMessage=sprintf('Number of QSOs loaded: %i',size(Data,1));
disp(DataLengthMessage);


%%% BROAD DATA PRODUCER %%%
% ------------------------------------------------------------------
% 1. Select objects with a usable z_B measurement for the chosen line.
% ------------------------------------------------------------------

% Display message on screen
BroadMessage=sprintf('Broad line / test line: %s',BroadLineName);
disp(BroadMessage);

% Line quality based filtering
%
% The six fitted quantities for line k occupy columns 6*k through 6*k+5;
% their uncertainties occupy columns 48+6*k through 48+6*k+5. The third
% element is the line flux and the fourth element is log line luminosity.
LineData=Data(:,6*BroadLine:6*BroadLine+5);
LineErrData=Data(:,48+6*BroadLine:48+6*BroadLine+5);
LineFlux=abs(LineData(:,3)); % 'abs' because tested line can be an absorption line with negative flux
FluxError=LineErrData(:,3);
LogLLine=LineData(:,4);
% Enforce basic flux S/N and luminosity requirements based on
% recommendations in Wu & Shen
FiltInds1a=find((LineFlux./FluxError)<=2);
FiltInds1b=find(LineFlux<=0);
FiltInds1c=find(FluxError<=0);
FiltInds2=find((LogLLine<=38)|(LogLLine>=48));
FiltInds12=[FiltInds1a;FiltInds1b;FiltInds1c;FiltInds2];
FiltInds12=unique(FiltInds12);
Data(FiltInds12,:)=[];
    % Display message on screen
    Filter1Message=sprintf('Filtered by selected-line flux/luminosity quality: %i',length(FiltInds12));
    disp(Filter1Message);
    Filtered=Filtered+length(FiltInds12);
clear FiltInds1a FiltInds1b FiltInds1c FiltInds2 FiltInds12;

% Line statistics based filtering
%
% Statistics columns are available only for the line complexes listed below.
% The script skips [O III] and Si IV because the original input format does
% not provide the same statistic columns for them.
if(BroadLine==1) StatData=Data(:,102:103); end; % HBeta complex
if(BroadLine==3) StatData=Data(:,112:113); end; % Ca II location statistics
if(BroadLine==4) StatData=Data(:,114:115); end; % [O II] location statistics
if(BroadLine==5) StatData=Data(:,104:105); end; % Mg II complex
if(BroadLine==6) StatData=Data(:,106:107); end; % C III] complex
if(BroadLine==7) StatData=Data(:,108:109); end; % C IV complex
if((BroadLine<8)&(BroadLine~=2))
    N_pix_max=max(StatData(:,2));
    % Enforce reduced-chi-square and pixel-coverage cuts based on
    % recommendations in Wu & Shen
    FiltInds3=find(StatData(:,2)<=0.5*N_pix_max);   
    FiltInds4=find(StatData(:,1)>2);
    FiltInds4a=find(StatData(:,1)<0);
    FiltInds34=[FiltInds3;FiltInds4;FiltInds4a];
    FiltInds34=unique(FiltInds34);
    Data(FiltInds34,:)=[];
        % Display message on screen
        Filter2Message=sprintf('Filtered by selected-line fit statistics: %i',length(FiltInds34));
        disp(Filter2Message);
        Filtered=Filtered+length(FiltInds34);
    clear FiltInds3 FiltInds4 FiltInds4a FiltInds34 StatData N_pix_max;
end

% Filtering out QSOs without broad line Z_SYS
%
% Drop rows missing z_line or z_line_err.
FiltInds7=find(Data(:,117+BroadLine)<0);
FiltInds8=find(Data(:,125+BroadLine)<0);
FiltInds78=[FiltInds7;FiltInds8];
FiltInds78=unique(FiltInds78);
Data(FiltInds78,:)=[];
    % Display message on screen
    Filter3Message=sprintf('Filtered because selected-line z_B or z_B_err is unavailable: %i',length(FiltInds78));
    disp(Filter3Message);
    Filtered=Filtered+length(FiltInds78);
clear FiltInds7 FiltInds8 FiltInds78;

% Stop with error message if the filters removed all objects.
if(size(Data,1)==0) error('ERROR (BROAD DATA): all data were filtered out.'); end

%%% END BROAD DATA PRODUCER %%%


%%% NARROW DATA PRODUCER %%%
% ------------------------------------------------------------------
% 2. Select objects with a usable z_N measurement.
% ------------------------------------------------------------------

% The filtering criteria and processes here are the same as the ones
% applied in the BROAD DATA PRODUCER part. For detailed comments on these,
% see the BROAD DATA PRODUCER part.

% Line quality based filtering (OIII_5007)
LineData1=Data(:,12:17);
LineErrData1=Data(:,60:65);
LineFlux1=LineData1(:,3);
FluxError1=LineErrData1(:,3);
LogLLine1=LineData1(:,4);
FiltInds1a1=find((LineFlux1./FluxError1)<=2);
FiltInds1b1=find(LineFlux1<=0);
FiltInds1c1=find(FluxError1<=0);
FiltInds21=find((LogLLine1<=38)|(LogLLine1>=48));
FiltInds121=[FiltInds1a1;FiltInds1b1;FiltInds1c1;FiltInds21];
FiltInds121=unique(FiltInds121);
Data(FiltInds121,119)=(-999)*ones(size(Data(FiltInds121,119)));

% Line quality based filtering (CaII_3934)
LineData2=Data(:,18:23);
LineErrData2=Data(:,66:71);
LineFlux2=abs(LineData2(:,3)); % 'abs' because this is an absorption line with negative flux
FluxError2=LineErrData2(:,3);
LogLLine2=LineData2(:,4);
FiltInds1a2=find((LineFlux2./FluxError2)<=2);
FiltInds1b2=find(LineFlux2<=0);
FiltInds1c2=find(FluxError2<=0);
FiltInds22=find((LogLLine2<=38)|(LogLLine2>=48));
FiltInds122=[FiltInds1a2;FiltInds1b2;FiltInds1c2;FiltInds22];
FiltInds122=unique(FiltInds122);
Data(FiltInds122,120)=(-999)*ones(size(Data(FiltInds122,120)));

% Line quality based filtering (OII_3728)
LineData3=Data(:,24:29);
LineErrData3=Data(:,72:77);
LineFlux3=LineData3(:,3);
FluxError3=LineErrData3(:,3);
LogLLine3=LineData3(:,4);
FiltInds1a3=find((LineFlux3./FluxError3)<=2);
FiltInds1b3=find(LineFlux3<=0);
FiltInds1c3=find(FluxError3<=0);
FiltInds23=find((LogLLine3<=38)|(LogLLine3>=48));
FiltInds123=[FiltInds1a3;FiltInds1b3;FiltInds1c3;FiltInds23];
FiltInds123=unique(FiltInds123);
Data(FiltInds123,121)=(-999)*ones(size(Data(FiltInds123,121)));

% Line statistics based filtering (CAII_LOC_STAT)
StatData=Data(:,112:113);
N_pix_max=max(StatData(:,2));
FiltInds3=find(StatData(:,2)<=0.5*N_pix_max);   
FiltInds4=find(StatData(:,1)>2);
FiltInds4a=find(StatData(:,1)<0);
FiltInds34=[FiltInds3;FiltInds4;FiltInds4a];
FiltInds34=unique(FiltInds34);
Data(FiltInds34,120)=(-999)*ones(size(Data(FiltInds34,120)));
clear StatData N_pix_max FiltInds3 FiltInds4 FiltInds4a FiltInds34;

% Line statistics based filtering (OII_LOC_STAT)
StatData=Data(:,114:115);
N_pix_max=max(StatData(:,2));
FiltInds3=find(StatData(:,2)<=0.5*N_pix_max);   
FiltInds4=find(StatData(:,1)>2);
FiltInds4a=find(StatData(:,1)<0);
FiltInds34=[FiltInds3;FiltInds4;FiltInds4a];
FiltInds34=unique(FiltInds34);
Data(FiltInds34,121)=(-999)*ones(size(Data(FiltInds34,121)));
clear StatData N_pix_max FiltInds3 FiltInds4 FiltInds4a FiltInds34;

% Filtering out QSOs without narrow line Z_SYS or Z_SYS_ERR. Rows are not 
% removed here unless all three narrow-line tracers are unavailable.
FiltInds5=find( (Data(:,119)<0)&(Data(:,120)<0)&(Data(:,121)<0) ); % [O III] 5007, z column 119; Ca II 3934, z column 120; [O II] 3728, z column 121;
FiltInds6=find( (Data(:,127)<0)&(Data(:,128)<0)&(Data(:,129)<0) ); % [O III] 5007, z_err column 127; Ca II 3934, z_err column 128; [O II] 3728, z_err column 129;
FiltInds56=[FiltInds5;FiltInds6];
FiltInds56=unique(FiltInds56);
Data(FiltInds56,:)=[];
    % Display message on screen
    Filter4Message=sprintf('Outfiltered (QSOs without narrow line Z_SYS): %i',length(FiltInds56));
    disp(Filter4Message);
    Filtered=Filtered+length(FiltInds56);

% Stop with error message if the filters removed all objects.
if(size(Data,1)==0) error('ERROR (NARROW DATA): All data filtered out.'); end

%%% END NARROW DATA PRODUCER %%%


%%% V_PEC PRODUCER %%%
% ------------------------------------------------------------------
% 3. Compute z_N, Delta v, and the Delta v uncertainty.
% ------------------------------------------------------------------

% Defining input parameters
c=299792.458; % speed of light in km/s

% Main cycle
ColNum=size(Data,2); % original number of columns in data matrix stored before future extensions
for i=1:size(Data,1)
    
    % Setting up zB
    zB=Data(i,117+BroadLine);
    zB_err=Data(i,125+BroadLine);
    
    % We set Z_SYS of the tested line to -1 to prevent the selected test 
    % line from also contributing to z_N when BroadLine is one of the 
    % narrow lines.
    Data(i,117+BroadLine)=-1;
    
    % Setting up zN
    zN_vect=Data(i,119:121);
    zN_err_vect=Data(i,127:129);
    
    % Filtering out QSOs with no narrow-line tracers.
    DelInds1=find(zN_err_vect<=0);
    DelInds2=find(zN_vect<=0);        
    DelInds=[DelInds1,DelInds2];
    DelInds=unique(DelInds);
    zN_vect(DelInds)=[];
    zN_err_vect(DelInds)=[];

    % Calculating total zN error.
    zN_err=sqrt(sum(zN_err_vect.^2));

    % Calculating and storing v_pec and v_pec error measures
    if(length(zN_vect)>0) % if narrow-line tracer available
        zN=sum(zN_vect./zN_err_vect.^2)/sum(1./zN_err_vect.^2);
        Data(i,ColNum+1)=zN; % storing zN in output matrix
        Data(i,ColNum+2)=((zB-zN)/(1+zN))*c; % v_pec
        Data(i,ColNum+3)=length(zN_vect); % number of narrow-line tracers used in v_pec calculation
        Data(i,ColNum+4)=(c/abs(1+zN))*sqrt(zB_err^2+((1+zB)/(1+zN))*zN_err^2); % v_pec error using error propagation for v_pec
        Data(i,ColNum+5)=zB; % storing zB in output matrix
        UsedLine(i)=1;
    else % if narrow-line tracer NOT available
        Data(i,ColNum+1)=-1;
        Data(i,ColNum+2)=-1;
        Data(i,ColNum+3)=length(zN_vect);
        Data(i,ColNum+4)=-1;
        Data(i,ColNum+5)=zB;
        UsedLine(i)=0;
    end
end
Data(find(UsedLine==0),:)=[];
    % Display message on screen
    Filter5Message=sprintf('Filtered after z_N calculation because no narrow line remained: %i',length(find(UsedLine==0)));
    disp(Filter5Message);
    Filtered=Filtered+length(find(UsedLine==0));

% Stop with error message if the filters removed all objects.
if(size(Data,1)==0) error('ERROR (V_PEC DATA): All data filtered out.'); end

%%% END V_PEC PRODUCER %%%


%%% CORRELATION TEST %%%

% ------------------------------------------------------------------
% 4. Apply catalogue-consistency and velocity-range cuts.
% ------------------------------------------------------------------

Dev=abs(Data(:,ColNum+1)-Data(:,4))./Data(:,5);
FiltInds3=find(Dev>3);
Data(FiltInds3,:)=[];
    % Display message on screen
    Filter8Message=sprintf('Filtered because calculated z_N differs from catalogue Z_SYS by >3 sigma: %i',length(FiltInds3));
    disp(Filter8Message);
    % Display message on screen (summarizing all basic quality cuts)
    Filtered=Filtered+length(FiltInds3);      
    Filter88Message=sprintf('Total necessarily filtered by basic quality cuts: %i',Filtered);
    disp(Filter88Message);

% Remove nearly stationary systems, which are likely dominated by
% non-recoiling SMBHs, and very high velocities where line-window edge
% effects can create artificial excesses.
FiltInds1=find((abs(Data(:,ColNum+2))>2700)|(abs(Data(:,ColNum+2))<45));

% Physical BLR consistency cut sigma_B > |Delta v|, written using 
% v sigma_B = FWHM/(2*sqrt(2*log(2))). IMPORTANT NOTE: It is physically 
% motivated for broad-line tracers such as HBeta_broad, but it is not 
% appropriate for narrow-line null tests unless the goal is specifically to 
% reproduce the 'with consistency cut' variant. Apply this cut only when
% BroadLine==1.
FWHM=Data(:,6*BroadLine+4);
FiltInds2=find((2*sqrt(2*log(2))*abs(Data(:,ColNum+2))./FWHM)>=1);

% Applying cuts
FiltIndsPHYS=[FiltInds1;FiltInds2];
FiltIndsPHYS=unique(FiltIndsPHYS);
Data(FiltIndsPHYS,:)=[];
    % Display message on screen
    Filter7Message=sprintf('Filtered by |Delta v| and BLR-consistency cuts: %i',length(FiltIndsPHYS));
    disp(Filter7Message);


% ------------------------------------------------------------------
% 5. Correlate |Delta v| with Delta(g-i) and write the output table.
% ------------------------------------------------------------------
    
% Correlation test
AllInds=size(Data,1);
vp=Data(1:AllInds,ColNum+2);
DGMI=Data(1:AllInds,136);
[rS,pS]=corr(abs(vp),DGMI,'Type','Spearman');
    % Display message on screen
    OutMessage0a=sprintf('Number of QSOs used in the correlation test: %i',AllInds);
    disp(OutMessage0a);
    OutMessage1=sprintf('[r_Spearman, p_Spearman] =  %d  %d',rS,pS);
    disp(OutMessage1);

% Saving output file
disp('Saving output file...');
OutFile=sprintf('%s_corr_data.txt',BroadLineName);
OutData(:,1:3)=Data(:,1:3);             % PLATE, MJD, FIBERID
OutData(:,4)=Data(:,ColNum+5);          % z_B
OutData(:,5)=Data(:,125+BroadLine);     % z_B uncertainty
OutData(:,6:8)=Data(:,119:121);         % [O III], Ca II, [O II] z values
OutData(:,9:11)=Data(:,127:129);        % corresponding z uncertainties
OutData(:,12)=vp;                       % Delta v [km/s]
OutData(:,13)=Data(:,ColNum+4);         % Delta v uncertainty [km/s]
OutData(:,14)=DGMI;                     % Delta(g-i)
OutData(:,15)=Data(:,137);              % Delta(g-i) uncertainty
OutData(:,16)=Data(:,6*BroadLine+4);    % selected-line FWHM [km/s]
OutData(:,17)=Data(:,116);              % LOGMBH
OutData(:,18)=Data(:,117);              % LOGMBH_ERR
save(OutFile,'OutData','-ascii');

%%% END CORRELATION TEST %%%

