% plotter from saved data

filename = "alu_plotdata.mat";
filename = "rubber_plotdata.mat";
plot_data.matName = "alu";
plot_data.matName = "rubber";

load(filename)
frameNum = plot_data.frameNum;
nodeNum = plot_data.nodeNum;
surfLevel = plot_data.surfLevel;
zeroVec2 = zeros(nodeNum,2);
E = plot_data.E;
branchNum = plot_data.branchNum;

pos3 = 1200;
pos4 = 350;

addX = 0.15;
fmain=figure('Name',"Deformed Configuration",'Visible','on','Position',[10,300,pos3,pos4],'Color',[1,1,1]);
figNum = 1;
for ii=1:286:frameNum
        RFTforce = plot_data.RFTforce(:,:,ii) ;
        RFTflow = plot_data.RFTflow(:,:,ii);
        nodeX = plot_data.nodeX(:,:,ii) + 0.15*(figNum-1);
        nodeY = plot_data.nodeY(:,:,ii);
        veloNew = plot_data.velo(:,:,ii);
        nodeNorm = plot_data.nodeNorm(:,:,ii) ;
        elemNorm = plot_data.elemNorm(:,:,ii) ;
        plotter_pretty(nodeX,nodeY,RFTforce,veloNew,branchNum,nodeNum,0,...
            surfLevel,RFTflow)

        figNum = figNum+1;

    hold on
end
axis equal
figname = pwd+"\"+sprintf("%s_completeFig.pdf",plot_data.matName);
exportgraphics(gcf,figname,'ContentType','vector','BackgroundColor','none') % For PDF
% 

function plotter_pretty(nodeX,nodeY,force,velo,branchNum,nodeNum,currentTime,...
    surfLevel,RFTflow)
    %colors
    colors = spring(10);
    veloColor = colors(7,:);
    plasticColor = colors(3,:);
    winterColors = winter(8);
    elasticColor = winterColors(end-1,:);

    quiverWidth = 1;
    plot_scale = 1;

    topDispY=0;
    topDispX=0;
    % cla
    hold on 
    xNew=nodeX;
    yNew=nodeY;
    % axis equal
    % ylim([0,0.25])
    % xlim([-0.1,0.1])
    x1=zeros(nodeNum,2*branchNum);
    x2=zeros(nodeNum,2*branchNum);
    for bb=1:branchNum
        for i=1:(nodeNum-1)
            x_ind = (bb-1)*2+1;
            y_ind = (bb-1)*2+2;
            x1(i,x_ind:y_ind)=[xNew(i,bb)-topDispX,yNew(i,bb)-topDispY];
            x2(i,x_ind:y_ind)=[xNew(i+1,bb)-topDispX,yNew(i+1,bb)-topDispY];
            plot([x1(i,x_ind),x2(i,x_ind)],[x1(i,y_ind),x2(i,y_ind)],'ko','lineWidth',1,'MarkerSize',3,'MarkerFaceColor', 'k');
            plot([x1(i,x_ind),x2(i,x_ind)],[x1(i,y_ind),x2(i,y_ind)],'k-','lineWidth',2.5);
            % plot((x1(i,x_ind)+x2(i,x_ind))/2,(x1(i,y_ind)+x2(i,y_ind))/2,'ms','lineWidth',1.5,'MarkerSize',5)
        end
    end
    % scaleVecY = 0.*ones(1,branchNum);
    % scaleVecX = 1e3.*ones(1,branchNum);
    % nodeX = [1e5*ones(1,branchNum);nodeX];
    % nodeY = [1e5*ones(1,branchNum);nodeY];
    veloX = velo(:,1:2:2*branchNum);
    veloY = velo(:,2:2:2*branchNum);
    % veloX = [scaleVecX;veloX];
    % veloY = [scaleVecY;veloY];
    veloQuiv = quiver(nodeX(:),nodeY(:),veloX(:),veloY(:),...
        'Color',veloColor,'LineWidth',quiverWidth);
    veloQuiv.AutoScaleFactor = 0.1;
    forceX = force(:,1:2:2*branchNum);
    forceY = force(:,2:2:2*branchNum);


    flowForceX = forceX;
    flowForceY = forceY;
    flowForceX(~RFTflow) = 0;
    flowForceY(~RFTflow) = 0;
    % flowForceX = [scaleVecX;flowForceX];
    % flowForceY = [scaleVecY;flowForceY];
    flowForceQuiv = quiver(nodeX(:),nodeY(:),flowForceX(:),flowForceY(:),...
        'Color',plasticColor,'LineWidth',quiverWidth);
    

    elasticForceX = forceX;
    elasticForceY = forceY;
    elasticForceX(RFTflow) = 0;
    elasticForceY(RFTflow) = 0;
    % elasticForceX = [scaleVecX;elasticForceX];
    % elasticForceY = [scaleVecY;elasticForceY];
    elasticForceQuiv = quiver(nodeX(:),nodeY(:),elasticForceX(:),elasticForceY(:),...
        'Color',elasticColor,'LineWidth',quiverWidth);
    flowForceQuiv.AutoScaleFactor =     plot_scale;
    elasticForceQuiv.AutoScaleFactor =  plot_scale;

    plot([-0.1,1],surfLevel.*[1,1],'k-','LineWidth',1.5)
    axis off



    %
    % script to standardize present figure

    axisFontSize =          24;
    titleFontSize =         24;
    legendFontSize =        18;
    fontsize =              18;
    
    interpreter = 'latex';
    
    ax = gca;
    % fig = gcf;
    
    
    ax.TickLabelInterpreter = interpreter;
    ax.FontSize = fontsize;
    
    ax.XLabel.FontSize = axisFontSize;
    ax.XLabel.Interpreter = interpreter;
    ax.YLabel.FontSize = axisFontSize;
    ax.YLabel.Interpreter = interpreter;
    ax.Title.FontSize = titleFontSize;
    ax.Title.Interpreter = interpreter;
    ax.Title = [];
    % ax.Legend.FontSize = legendFontSize;
    % ax.Legend.Interpreter = interpreter;

        % legend([veloQuiv,elasticForceQuiv,flowForceQuiv],{"velocity","traction (elastic)","traction (plastic)"},...
        % 'fontsize',legendFontSize,'fontName','CMU Serif')

end


