% eRFT + soft wheel runner
% grousers at nodes, no moment contribution, no y-depth difference to
% center calculated
% input:
% output:
% connects to implicit RFT solcer
%% 7/29/2025
close all
%importing data for RFT
alfaX = importdata("alfaX_MPM_Alu.txt");
alfaZ = importdata("alfaZ_MPM_Alu.txt");
betaset = importdata("beta_MPM.txt");

%defining material properties
E = 1e6; % Young's Modulus [Pa]
longSide = .10;
thickness = .05;

I = 1/12*longSide*thickness^3; %2nd area moment
EI = E*I;
lambda = 1000*thickness*longSide; %mass per length (density=2700kg/m^3)

%read geometry input
nodePos = importdata("wheelData.txt",'\t');
nodeX = nodePos(:,1); %x positions of nodes
nodeY = nodePos(:,2);

nodeXOld = nodeX;
nodeYOld=  nodeY;

nodeNum = size(nodeX,1);
elemNum=nodeNum;
radius = ones(nodeNum,1).*nodeX(1);

%calculating ds assuming all elements are the same length
ds = sqrt((nodeX(1)-nodeX(2))^2+(nodeY(1)-nodeY(2))^2);
dA = ds*longSide;
c = 0.5;
dh = ds.*c;
dhArea = dh*longSide;
% discretizing time
totalT = 7; %[s]
dt = 1e-5; % timestep size [s] %ADD EI multipkliter
time = 0:dt:totalT;
steps=length(time); % number of timesteps
dampCoeff = 0.005; %curvature rate based damping coefficient

% initial velo
veloNorm = zeros(nodeNum,1);
veloTang = zeros(nodeNum,1);
veloNew = zeros(nodeNum,2);
nodeNorm = zeros(nodeNum,2);
angles = zeros(nodeNum,1);
gravity = -9.81*lambda.*ds.*[ones(nodeNum,2)];
gravity(:,1) = 0;

RFTforce = zeros(nodeNum,2);
RFTflow= false(nodeNum,1);
RFTold=RFTforce;
surfLevel = -0.26;
kRFT=1e6;

grouserRFTforce = zeros(nodeNum,2);
grouserRFTflow= false(nodeNum,1);
grouserOld = grouserRFTforce;
grouserY = nodeY;

force=gravity+RFTforce;
% applied torque at wheel center, to be distributed venly among nodes
torque = 100; 
%for now I am splitting torque at the start using initial radius,
%can/shoudl switch to rpesent radoius later
torqueMomentPerNode = torque/nodeNum;
grouserMoments = zeros(nodeNum,1);
%storage variables
centerX = zeros(steps,1);
centerY = zeros(steps,1);
powerTime = zeros(steps,1);

zeroVec = zeros(nodeNum,1);
zeroVec2 = zeros(nodeNum,2);

[nodeNormOld,~,~,elemNormOld,~,~,~] = ...
        geoCalcs_wheel_momentApplied(nodeX, nodeY, elemNum, nodeNum,...
        ds,EI,dampCoeff,veloNorm,torqueMomentPerNode,grouserMoments);


%plotting/video generation parameters
sampleFreq = 1e3;
pos3 = 1000;
pos4 = 400;
fmain=figure('Name',"Deformed Configuration",'Visible','on','Position',[100,300,pos3,pos4],'Color',[1,1,1]);
plotter_wheel_grouser_at_node(nodeX,nodeY,nodeNormOld,dh,RFTforce,zeroVec2,...
    veloNew,nodeNum,0,surfLevel,RFTflow)
frameNum = (steps-1)/sampleFreq + 1;

videoName = (pwd+"\"+"animations\"+sprintf("wheel7_torque%.1e_E%.1e",torque,E));
writer=VideoWriter(videoName,'Uncompressed AVI');
delete((videoName+".avi"))
writer.FrameRate=20;
open(writer);
figNum = 1;
writeVideo(writer, getframe(fmain));

tStart = tic; %starting timer for main loop
for t = 1:steps
    % geometry calculations
    [nodeNorm,nodeTang,elemTang,elemNorm,Kold,V,dVds] = ...
        geoCalcs_wheel_momentApplied(nodeX, nodeY, elemNum, nodeNum,...
        ds,EI,dampCoeff,veloNorm,torqueMomentPerNode,grouserMoments);
    % velocity update
    RFTforce=RFTold;
    [nodeX,nodeY,veloNew,veloNorm,veloTang,T] = constitutiveMomentumUpdate_wheel...
        (nodeX,nodeY,Kold,V,dVds,lambda,dt,force,veloNorm, veloTang,nodeNorm,...
        nodeTang,elemTang,nodeNum,elemNum,ds,0);
    [RFTforce, RFTflow] = RFT_solver2(longSide,veloNew,RFTforce,...
        dt,nodeTang,nodeY,nodeNum,1,kRFT,surfLevel,betaset,alfaX,alfaZ);

    RFTold = RFTforce;

    % calculating work according to Ken email
    x = nodeX - circshift(nodeX,1);
    y = nodeY - circshift(nodeY,1);
    dx = (nodeX - nodeXOld) - circshift((nodeX-nodeXOld),1);
    dy = (nodeY - nodeYOld) - circshift((nodeY-nodeYOld),1);

    dTheta = (x.*dy - y.*dx)./ds^2;

    powerTime(t) = sum(dTheta.*torqueMomentPerNode);    
% calculating grouser center Y poistion
    % grouserY = (nodeY + circshift(nodeY,-1))./2 + elemNorm(:,2).*dh./2;
    grouserY = nodeY;

% calculating grouser RFT force
    grouserNorm = nodeTang;
    grouserTang = nodeNorm;
    [grouserRFTforce, grouserRFTflow] = RFT_solver2(longSide*dh/ds,veloGrouser,RFTforce,...
        dt,grouserTang,grouserY,nodeNum,1,kRFT,surfLevel,betaset,alfaX,alfaZ);

    grouserOld = grouserRFTforce;

    % zeroing out forces on back side of wheel
    RFTforce(dot(RFTforce,nodeNorm,2)>0,:) = 0;
    force=gravity+RFTforce+grouserRFTforce;
    % force=gravity+RFTforce;
    forcePlot = force-gravity;
    centerX(t) = mean(nodeX);
    centerY(t) = mean(nodeY);

    nodeXOld = nodeX;
    nodeYOld = nodeY;
% plotting & animation generation
    if mod(t-1,sampleFreq)==0

        plotter_wheel_grouser_at_node(nodeX,nodeY,nodeNorm,dh,RFTforce,...
            grouserRFTforce,veloNew,nodeNum,time(t),surfLevel,RFTflow) 
        % figname = pwd+"\"+"figs\"+sprintf("wheel_7b_E%.1e_fig%d.pdf",E,figNum);
        % exportgraphics(gcf,figname,'ContentType','vector') % For PDF
        % figNum = figNum+1;

        writeVideo(writer, getframe(fmain));


    end

end


%%
close(writer)

totalTime = toc(tStart);
timeText = sprintf("total runtime = %.3d minutes",totalTime/60);
disp(timeText)

figure(8)
set(figure(8),'windowStyle','docked')
plot(time,powerTime)
filename = "wheelWorkData" + "\" + sprintf("wheel7_grousered_torque_%.1e_E%.1e.mat",torque,E);
save(filename,"time","powerTime",'centerX','centerY');