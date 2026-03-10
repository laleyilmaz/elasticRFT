function [force_out,flowState,gammasol] = elasticRFTcheck2(trial, ...
    beta, depth,betaset,alfaX,alfaZ)
% elastic RFT corrector step.
% checks whether trial traction is within yield locus
% if trial traction is outside yield locus, applies the return step to
% define a new traction that lies on the yield locus.
%
% inputs ------------------------
% trial: trial traction at the node
% beta: tilt angle at the node
% depth: depth of the node from the surface (as absolute value)
% betaset: set of betas corresponding to nodes for yield tractions
% alfaX: alphaX values for the material
% alfaZ: alphaZ values for the material
%
% outputs ------------------------
% force_out: the RFT force at the node after solving the trial return
%       algorithm
% flowState: 1 or 0 depending on whether the traction corresponds to a flow
%       state (1) or elastic state (0)
% gammasol: angle of attack gamma corresponding to the velocity direction
%       that satisfies the trial-return steps

%set default flowState
flowState = false;
%finding nearest tilt angle beta corresponding to a vertex on the yield surface
ii=max(find(beta>=betaset)); 

% if the beta corresponds to a vertex, use the alpha values at the vertex
if beta==betaset(ii)
    ax=alfaX(:,ii);
    ax=-ax;
    az=alfaZ(:,ii);
else % if beta value between two vertices, linearly interpolate for alpha
    rat=(beta-betaset(ii))/(betaset(ii+1)-betaset(ii)); 
    ax=alfaX(:,ii)*(1-rat)+alfaX(:,ii+1)*rat;
    ax=-ax;  %  There is a sign convention in alfaX data we use that requires (-)
    az=alfaZ(:,ii)*(1-rat)+alfaZ(:,ii+1)*rat;
end

gammasol = 0;

% Trial check. 1 = trial accepted.  0 means outside envelope. 
check=inpolygon(trial(1),trial(2),depth*ax,depth*az); 

if check==1
    force_out=trial;
else %trial force outside yield locus, must apply return algorithm
% this part of the code implements 
% Section 7.2: Solving for the Plastic Velocity Direction for Linear Elastic Velocity    
    flowState = true;
    %creating more gamma & alphas to get refined polyxpoly crossing
    inc=pi/(12*20); 
    gammaext2 = -pi/2:inc:7*pi/2;
    alphaxext2=interp1(-pi/2:pi/12:7*pi/2,[ax;ax(2:end)],gammaext2);
    alphazext2=interp1(-pi/2:pi/12:7*pi/2,[az;az(2:end)],gammaext2);
    % find solutions for angle of attack
    newSol = polyxpoly(gammaext2,sum([sin(gammaext2);-cos(gammaext2)].*[alphaxext2*depth-trial(1);alphazext2*depth-trial(2)]),[-pi/2,7*pi/2],[0,0]);
    % if the solution is greater than 3*pi/2 it gets mapped back into the
    % region of gamma's definition
    newSol(newSol>3*pi/2) = newSol(newSol>3*pi/2)-2*pi;
    G=unique(newSol);
    % making sure that for the interpolation point, the new traction value
    % lies within the yield surface (this is a rearrangement of equation 51
    % by swapping the =y_RFT in equation 47 to a <=y_RFT
    iii=find(sum([-cos(G');-sin(G')].*[interp1(-pi/2:pi/12:3*pi/2,ax,G')*depth-trial(1);interp1(-pi/2:pi/12:3*pi/2,az,G')*depth-trial(2)])>=0);
    gammasolset=G(iii)';
    % picking the solution closest to the locus
    [M,iiii]=min(sum([interp1(-pi/2:pi/12:3*pi/2,ax,gammasolset)*depth-trial(1);interp1(-pi/2:pi/12:3*pi/2,az,gammasolset)*depth-trial(2)].^2));
    gammasol=gammasolset(iiii);
    force_out = [interp1(-pi/2:pi/12:3*pi/2,ax,gammasol)*depth,interp1(-pi/2:pi/12:3*pi/2,az,gammasol)*depth];
    % if somehow there are no solutions, return trial tractions and retry
    % the algorithm on the next step
    if isempty(force_out)==1
        force_out=[trial(1),trial(2)];
        gammasol = 99;
    end

end
