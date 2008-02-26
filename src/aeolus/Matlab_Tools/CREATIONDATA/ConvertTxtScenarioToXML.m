function [startTimeKnmi,nbProfile] = ConvertTxtScenarioToXML(DataDir,scenarioPath,mieflag)

% Input arguments :
%
% - DATADIR is the name of the directory containing the ascii data 
%
% - MIEFLAG is a variable selecting the mie contribution from the knmi
%   ascii file. MIEFLAG can take the values : 'all' (aerosol + cloud
%   contribution), 'cloud' (only cloud contribution), 'aerosol' (only
%   aerosol contribution), 'none' (no mie contribution)
%
%
%   Revision 1.1    6 Jan 2006  Marie-Laure Denneulin
%   Initial Revision
%
%   Revision 1.2    6 Jan 2006  Marie-Laure Denneulin


DefinePaths;

TestDataKNMI = exist(fullfile(DataPath,DataDir),'dir');
TestDataOther = exist(fullfile(DataPathNew,DataDir),'dir');

if TestDataKNMI == 7,
    pathDataLocal = DataPath;
elseif TestDataOther == 7,
    pathDataLocal = DataPathNew;
else fprintf('Erreur : les donnees specifiees n existe pas');
end
DataNameFull = dir(fullfile(pathDataLocal,DataDir,'*.asc'));
DataNameFull = DataNameFull.name;


fid=fopen(fullfile(pathDataLocal,DataDir,DataNameFull));
tmp = textscan(fid, '%f%f',1,'headerlines',36,'delimiter',',');
nbProfile = tmp{1};
nbHeightBin = tmp{2};

startTimeKnmi=[];

for kprofile= 1: nbProfile,
    tmp2{kprofile} = textscan(fid,'%f%f%f%f%f%f%f%f%f%f%f%f%f',1,'delimiter',',');
    startTimeKnmi(kprofile,1) = tmp2{kprofile}{8}; %YY
    startTimeKnmi(kprofile,2) = tmp2{kprofile}{9}; %MM
    startTimeKnmi(kprofile,3) = tmp2{kprofile}{10}; %DD
    startTimeKnmi(kprofile,4) = tmp2{kprofile}{11}; %h
    startTimeKnmi(kprofile,5) = tmp2{kprofile}{12}; %m
    startTimeKnmi(kprofile,6)= tmp2{kprofile}{13}; %s
    
    tmp3{kprofile} = textscan(fid,'%f%f%f%f%f%f%f%f%f%f%f%f%f%f',nbHeightBin,'delimiter',',');
    hs = tmp3{kprofile}{1};
    T = tmp3{kprofile}{4};
    beta_m = tmp3{kprofile}{13};
    sigma_a = tmp3{kprofile}{10};
    beta_a = tmp3{kprofile}{9};
    windcomp_u = tmp3{kprofile}{5};
    beta_c = tmp3{kprofile}{11};
    sigma_c = tmp3{kprofile}{12};
    
    docNode = com.mathworks.xml.XMLUtils.createDocument('atmosphereProfileParameters');
    docRootNode = docNode.getDocumentElement;
    for i=1:nbHeightBin,
        thisElement = docNode.createElement('profileData');

        alt = docNode.createElement('altitude');
        alt.setAttribute('unit','kilometers');
        hlos = docNode.createElement('hlosWindVelocity');
        hlos.setAttribute('unit','meters/second');
        temp = docNode.createElement('temperature');
        temp.setAttribute('unit','celcius');
        molext = docNode.createElement('molExtinction');
        molext.setAttribute('unit','1E-6/meter');
        molback = docNode.createElement('molBackscatter');
        molback.setAttribute('unit','1E-6/meter/steradian');
        aerext = docNode.createElement('aerExtinction');
        aerext.setAttribute('unit','1E-6/meter');
        aerback = docNode.createElement('aerBackscatter');
        aerback.setAttribute('unit','1E-6/meter/steradian');

        alt.appendChild(docNode.createTextNode(num2str(hs(i)/1000)));
        hlos.appendChild(docNode.createTextNode(num2str(windcomp_u(i))));

        if T(i)==-99, T(i)=T(i)+273; end;
        temp.appendChild(docNode.createTextNode(num2str(T(i)-273)));

        molExtinction(i)=beta_m(i)*(8*pi/3);
        if beta_m(i)==-1,
            beta_m(i)=5e-5;
            molExtinction(i)=beta_m(i)*4;
        end;
        if beta_a(i)==-1, beta_a(i)=0;end;
        if sigma_a(i)==-1, sigma_a(i)=0;end;
        molext.appendChild(docNode.createTextNode(num2str(molExtinction(i)*1e6,'%10.3f')));
        molback.appendChild(docNode.createTextNode(num2str(beta_m(i)*1e6,'%10.3f')));
        
        switch mieflag
            case 'all'
                aerext.appendChild(docNode.createTextNode(num2str((sigma_a(i)+sigma_c(i))*1e6,'%10.3f')));
                aerback.appendChild(docNode.createTextNode(num2str((beta_a(i)+beta_c(i))*1e6,'%10.3f')));
            case 'aerosol'
                aerext.appendChild(docNode.createTextNode(num2str((sigma_a(i))*1e6,'%10.3f')));
                aerback.appendChild(docNode.createTextNode(num2str((beta_a(i))*1e6,'%10.3f')));
            case 'cloud'
                aerext.appendChild(docNode.createTextNode(num2str((sigma_c(i))*1e6,'%10.3f')));
                aerback.appendChild(docNode.createTextNode(num2str((beta_c(i))*1e6,'%10.3f')));
            case 'none'
                aerext.appendChild(docNode.createTextNode(num2str(0)));
                aerback.appendChild(docNode.createTextNode(num2str(0)));
        end


        thisElement.appendChild(alt);
        thisElement.appendChild(hlos);
        thisElement.appendChild(temp);
        thisElement.appendChild(molext);
        thisElement.appendChild(molback);
        thisElement.appendChild(aerext);
        thisElement.appendChild(aerback);

        docRootNode.appendChild(thisElement);
    end %for nbHeightBin
    Flag1=docNode.createElement('interpolateTemperatureFlag');
    Flag2=docNode.createElement('interpolateHlosWindVelocityFlag');
    Flag3=docNode.createElement('interpolateMolExtinctionFlag');
    Flag4=docNode.createElement('interpolateMolBackscatterFlag');
    Flag5=docNode.createElement('interpolateAerExtinctionFlag');
    Flag6=docNode.createElement('interpolateAerBackscatterFlag');

    Flag1.appendChild(docNode.createTextNode('true'));
    Flag2.appendChild(docNode.createTextNode('true'));
    Flag3.appendChild(docNode.createTextNode('true'));
    Flag4.appendChild(docNode.createTextNode('true'));
    Flag5.appendChild(docNode.createTextNode('true'));
    Flag6.appendChild(docNode.createTextNode('true'));

    docRootNode.appendChild(Flag1);
    docRootNode.appendChild(Flag2);
    docRootNode.appendChild(Flag3);
    docRootNode.appendChild(Flag4);
    docRootNode.appendChild(Flag5);
    docRootNode.appendChild(Flag6);

    xmlFileName = fullfile(scenarioPath,sprintf('Segment%02d_atmosphereProfileParameters.xml',kprofile));
    xmlwrite(xmlFileName,docNode);
end %for nbProfile
fclose(fid);
