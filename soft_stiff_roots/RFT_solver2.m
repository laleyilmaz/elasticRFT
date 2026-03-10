function [RFTforce, RFTflow] = RFT_solver2(side,veloNew,forcenew,dt,nodeTang,...
    nodeY,nodeNum,branchNum,kRFT,depth,betaset,alfaX,alfaZ)
% this function calculates the RFT forces at all nodes by looping through
% them and calling the trial-corrector algorithm (elasticRFTcheck2.m) 
% 
% inputs ------------------------
% side: nodeNum*(1*branchNum) array: length of one element, used to define traction from force
% veloNew: nodeNum*(2*branchNum) array: newly updated velocity values
% forcenew: nodeNum*(2*branchNum) array:
% dt: nodeNum*(1*branchNum) array:
% nodeTang: nodeNum*(2*branchNum) array:
% nodeY: nodeNum*(1*branchNum) array:
% nodeNum: scalar: number of nodes on each branch
% branchNum: scalar: number of branchs
% kRFT: scalar: RFT stiffness
% depth: depth of the node from the surface (as absolute value)
% betaset: set of betas corresponding to nodes for yield tractions
% alfaX: alphaX values for the material
% alfaZ: alphaZ values for the material
%
% outputs ------------------------
% RFTforce: nodeNum*(2*branchNum) array: containing the two components
%        of the RFT force at each node
% RFTflow: nodeNum*(1*branchNum) array: of 1s and 0s depending on whether 
%       the traction at a node corresponds to a flow state (1) or elastic state (0)
%



RFT_force_trial = forcenew/side - kRFT*dt*veloNew;
RFTflow = false(nodeNum,branchNum);
betas = zeros(nodeNum,branchNum);
gammas = zeros(nodeNum,branchNum);
for j=1:branchNum
    for i=1:nodeNum
        beta = -atan2(nodeTang(i,j*2),nodeTang(i,j*2-1)) ; % range 2*pi to 0
        if beta>pi/2 
            beta = beta-pi;
        elseif beta<-pi/2
            beta = beta+pi;
        end
        betas(i,j) = beta;
        if depth-nodeY(i,j)<0
            forcenew(i,2*j-1)=0;
            forcenew(i,2*j)=0;
        else
            [V,flowState,gammaSol]=elasticRFTcheck2(RFT_force_trial(i,(2*j-1):2*j),...
                beta,depth-nodeY(i,j),betaset,alfaX,alfaZ);
            forcenew(i,2*j-1)=V(1)*side;
            forcenew(i,2*j)=V(2)*side;
            RFTflow(i,j) = flowState;
            gammas(i,j) = gammaSol;
        end
        
    end
end
RFTforce = forcenew;

end

