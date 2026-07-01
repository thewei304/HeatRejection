steamTable = readtable('WaterProp.xlsx'); %Importing Table A-9
PF = readtable('HTC_PF.xlsx'); %Importing PF5060 properties

%Table chart for Ratio
results = table(Size=[0 8], ...
    VariableTypes=["double" , "double", "double" , "double", ...
    "double", "double" , "double", "string"], ...
    VariableNames=["Q Rej Total","Q Rej Primary","Q Rej Secondary", ...
    "Q Rej Side1" ,"Q Rej Side2","Q Rej Back","T water Exit", "Ratio"]);


%INPUT
Vtotal = 24;
Vdelta = 1;

Di = 0.0075; % inner diameter (m)
Do = 0.0095; % outer diameter (m)

%primary condenser parameters
npri = 26; %sets of tube passes for condenser
hpri = 11; %number of passes per set
lpri = 0.354; %length of each pass (m)

%secondary condenser parameters
nsec = 3; %sets of tube passes for condenser
hsec = 11; %number of passes per set
lback = 0.437; %length of each pass (m)
lside = 0.562; %length of each pass (m)
lsec = 2* lside + lback;
%End of Input

%thermally developed length
ltpri = npri*lpri;
ltback = nsec*lback;
ltside = nsec*lside;
ltsec = ltback + 2*ltside;

%Condenser Calculations
Lpri = npri * hpri * lpri; % Total primary tube length
Lsec_back = nsec * hsec * lback; % Total back tube length
Lsec_side = nsec * hsec * lside; % Total side tube length
Lsec = 2*Lsec_side + Lsec_back; % Total secondary tube length

%Cross section area of tube
ai = 0.25 * pi * (Di^2);

% Surface area of condensers
Aopri =  pi * Lpri * Do; 
Aipri =  pi * Lpri * Di;
Aoside =  pi * Lsec_side * Do;
Aiside =  pi * Lsec_side * Di; 
Aoback =  pi * Lsec_back * Do;
Aiback =  pi * Lsec_back * Di; 
Aosec =  2*Aoside +Aoback;
Aisec =  2*Aiside +Aiback; 

series = 0;   %Secondary condensers is connected in series
idx = 1; %Sorting the ratios tested
while series <2
    %Maximizing heat removal with water Flow rate
    Vsecond = 0: Vdelta : Vtotal;  %ranging secondary flow rate from 0lpm to Vtotal with increments of Vdelta lpm (start:increment:final)
    for i = 1:length(Vsecond)
        %assumption of Vsec = 0 , Vpri = 6
        Vsec = Vsecond(i);
        Vpri = Vtotal - Vsec;
        volume_ratio = Vpri + ":" + Vsec;  %string to show the ratio
        if series == 0   %Secondary Condensers in series
            extra = 2;
        else             %Secondary Condensers in series
            Vsec = Vsecond(i)/3;
            extra = 4;
            volume_ratio = volume_ratio + "/3"; 
        end
        %%%for making a loop for the other figures 
        primary = 0;
        while primary < extra
            %Assumptions
            Tc = 30;   %chiller
            Ta = 31.4; %average temp
            Ts = 36.94; %chamber steady state
            Tw = 31.4; %waterin
            h0 = interp1(PF.Twall, PF.htc_bundle_,Ta); %heat transfer coefficient of Dielectric coolant
            Qcalc = 0;    %reset
            Q = 3000;   %heat rejection assumption
            if primary == 0   %Using primary parameters
                V = Vpri;
                lt = ltpri;
                number = npri;
                Ao = Aopri;
                Ai = Aipri;
            elseif series == 1       %Assuming equal flow rate into side condensers
                V = Vsec/3;
                if primary == 1 && primary == 2
                    lt = ltside;
                    number = nsec;
                    Ao = Aoside;
                    Ai = Aiside;
                elseif primary == 3
                    lt = ltback;
                    number = nsec;
                    Ao = Aoback;
                    Ai = Aiback;
                end
            elseif series == 0 && primary == 1
                    V = Vsec;
                    lt = ltsec;
                    number = nsec;
                    Ao = Aosec;
                    Ai = Aisec;
            end
            %Setting loop for each flow rate
            while abs((Q-Qcalc)/Qcalc) >= 0.01 
                %interpolated results
                r = interp1(steamTable.Temp, steamTable.r_l,Ta); %density of water
                cp = interp1(steamTable.Temp, steamTable.cp_l,Ta);   %cp of water    
                mflow = V * r *(10^-3 /60);         %mass flow rate
                if mflow == 0                      % if mass flow rate is 0
                    delT = 0;
                    Q = 0;
                    Qcalc = 0;
                else
                    delT = Q /(mflow*cp); %Finding temperature change for condenser   
                    Ta = 0.5*delT + Tw; %new average value
                    Tcond = Ts - Ta; %Condensate final temp
                    
                    %Reynold's Number
                        
                    dynvisc = interp1(steamTable.Temp, steamTable.dvisc_l,Ta);   %dynamic viscosity of water
                    kw = interp1(steamTable.Temp, steamTable.k_l,Ta);   %Thermal Conductivity
                    Pr = interp1(steamTable.Temp, steamTable.Pr_l,Ta); %Prandlt number
                    vflow = V*(10^-3/60)/ai;
                    Re = r*vflow*Di/(dynvisc*number);
                    
                    if Re < 2100
                        if 0.05*Re*Pr*Di <= lt       %Check if it is thermally developed
                            Nu = 3.66;
                        else
                            Nu = 3.66 + 0.065*(Di/lt)*Re*Pr/(1 +0.04*((Di/lt)*Re*Pr)^2/3);   %Nusselt number for thermally developing region
                        end
                    else                               %turbulent flow 
                        f = (0.79*log(Re) - 1.64)^-2;  %assuming smooth surface
                        Nu = 0.125*f*Re*(Pr^(1/3));    %turbulent flow formula
                    end
                    
                    % Heat transfer coefficient of water
                    hi =  Nu * (kw/Di);                         
                    UA = ((hi*Ai)^-1 + (h0*Ao)^-1)^-1;
                    Qcalc = UA * delT * (1/log((Ts-Tw)/(Ts-Tw-delT)));
                    Q = 0.5 *(Qcalc + Q);              %Interpolating reference temperature
                    if delT > (Ts-Tw)              % for if flow rate is too slow
                        delT = Ts-Tw;
                        Ta = 0.5 * (Ts +Tw);
                        cp = interp1(steamTable.Temp, steamTable.cp_l,Ta);   %cp of water
                        Qcalc = mflow * cp * delT;
                        Q = Qcalc;
                    end 
                end
            end
            if primary == 0                     %Primary condenser
                Qpri = round(Qcalc,2);
                Twateroutpri = delT +Tw;
                m0 = mflow;
                T0 = delT + Tw;
            elseif primary == 1 && series == 0   %Secondary Condenser
                Qsec = round(Qcalc,2);
                Twateroutsec = delT +Tw;
                m1 = mflow;
                T1 = delT + Tw;
            elseif primary == 1 && series == 1    %Side Condenser1
                Qside1 = round(Qcalc,2);
                Twateroutside1 = delT +Tw;
                m2 = mflow;
                T2 = delT + Tw;
            elseif primary == 2     %Side Condenser2
                Qside2 = round(Qcalc,2);
                Twateroutside2 = delT +Tw;
                m3 = mflow;
                T3 = delT + Tw;
            elseif primary == 3   %Back Condenser
                Qback = round(Qcalc,2);
                Twateroutback = delT +Tw;
                m4 = mflow;
                T4 = delT + Tw;
            end
            primary = primary + 1; % Move to the next primary condition
        end
        if series == 0
            Qtotal = Qpri+ Qsec;
            Twaterexit = (m0*T0 +m1*T1)/(m0 + m1);  %since water temperature is low, formula can be used
            results(idx, :)= { Qtotal, Qpri, Qsec,0,0,0,Twaterexit, volume_ratio};
            idx = idx + 1;
        elseif series == 1
            Qtotal = Qpri+ Qside1 +Qside2 +Qback;
            Twaterexitbranch = (m0*T0 +m2*T2 +m3*T3 +m4*T4)/(m0 + m2 +m3 + m4);  %since water temperature is low, formula can be used
            results(idx, :) = { Qtotal, Qpri, 0, Qside1, Qside2, Qback,Twaterexitbranch, volume_ratio};
            idx = idx + 1;
        end
    end
    results(idx, "Ratio") = { "break"};      %Break line between Parallel and Series flow
    idx = idx + 1;
    series = series + 1;
end
results %printing results of series connection and parallel connections