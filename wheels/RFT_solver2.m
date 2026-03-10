function [RFTforce, RFTflow] = RFT_solver2(side,veloNew,forcenew,dt,nodeTang,nodeY,nodeNum,branchNum,kRFT,depth,betaset,alfaX,alfaZ)
k = kRFT;
D = depth;

RFT_force_tr = forcenew/side - k*dt*veloNew;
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
        if D-nodeY(i,j)<0
            forcenew(i,2*j-1)=0;
            forcenew(i,2*j)=0;
        else
            [V,flowState,gammaSol]=elasticRFTcheck2(RFT_force_tr(i,(2*j-1):2*j),beta,D-nodeY(i,j),betaset,alfaX,alfaZ);
            forcenew(i,2*j-1)=V(1)*side;
            forcenew(i,2*j)=V(2)*side;
            RFTflow(i,j) = flowState;
            gammas(i,j) = gammaSol;
        end
        
    end
end
RFTforce = forcenew;

end

