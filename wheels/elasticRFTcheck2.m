function [force_out,flowState,gammasol] = elasticRFTcheck2(trial, beta, depth,betaset,alfaX,alfaZ)
% global betaset alfaX alfaZ
%close all
flowState = false;
ii=max(find(beta>=betaset)); %finding nearest beta?

if beta==betaset(ii)
    ax=alfaX(:,ii);
    ax=-ax;
    az=alfaZ(:,ii);
else
    rat=(beta-betaset(ii))/(betaset(ii+1)-betaset(ii)); %linear interp between beta if not at exact beta?
    ax=alfaX(:,ii)*(1-rat)+alfaX(:,ii+1)*rat;
    ax=-ax;  %  There is a sign convention thing in alfaX data... I am flipping the plot, FYI
    az=alfaZ(:,ii)*(1-rat)+alfaZ(:,ii+1)*rat;
end
    gammasol = 0;

check=inpolygon(trial(1),trial(2),depth*ax,depth*az);  % Trial check. 1 = trial accepted.  0 means outside envelope. 
if check==1
    force_out=trial;
else
    flowState = true;
    inc=pi/(12*20); %creating more gamma points to get nice polyxpoly crossing?
    gammaext=-pi/2:inc:3*pi/2;
    % alphaxext=interp1(-pi/2:pi/12:3*pi/2,ax,gammaext); %
    % alphazext=interp1(-pi/2:pi/12:3*pi/2,az,gammaext); %
    % 
    % [G,V]=polyxpoly(gammaext,sum([sin(gammaext);-cos(gammaext)].*[alphaxext*depth-trial(1);alphazext*depth-trial(2)]),[-pi/2,3*pi/2],[0,0]);
    %extending to 7pi/2 to see if it can capture 3pi/2 as a solition
    gammaext2 = -pi/2:inc:7*pi/2;
    alphaxext2=interp1(-pi/2:pi/12:7*pi/2,[ax;ax(2:end)],gammaext2);
    alphazext2=interp1(-pi/2:pi/12:7*pi/2,[az;az(2:end)],gammaext2);
    newSol = polyxpoly(gammaext2,sum([sin(gammaext2);-cos(gammaext2)].*[alphaxext2*depth-trial(1);alphazext2*depth-trial(2)]),[-pi/2,7*pi/2],[0,0]);
    newSol(newSol>3*pi/2) = newSol(newSol>3*pi/2)-2*pi;
    G=unique(newSol);

    iii=find(sum([-cos(G');-sin(G')].*[interp1(-pi/2:pi/12:3*pi/2,ax,G')*depth-trial(1);interp1(-pi/2:pi/12:3*pi/2,az,G')*depth-trial(2)])>=0);
    gammasolset=G(iii)';
    [M,iiii]=min(sum([interp1(-pi/2:pi/12:3*pi/2,ax,gammasolset)*depth-trial(1);interp1(-pi/2:pi/12:3*pi/2,az,gammasolset)*depth-trial(2)].^2));
    gammasol=gammasolset(iiii);
    force_out = [interp1(-pi/2:pi/12:3*pi/2,ax,gammasol)*depth,interp1(-pi/2:pi/12:3*pi/2,az,gammasol)*depth];
    if isempty(force_out)==1
        force_out=[trial(1),trial(2)];
        gammasol = 99;
    end

end
% figure
% plot(trial(1),trial(2),'x')
%  hold on
%  plot(ax,az)
% plot(force_out(1),force_out(2),'o')
