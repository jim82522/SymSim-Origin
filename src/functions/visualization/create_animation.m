function create_animation(t,dynamics,x)
%  CREATE_ANIMATION Brief summary of this function.
% 
% Detailed explanation of this function.
x_1 = x(:,1);
z_1 = x(:,2);
x_2 = dynamics.x_2;             
x_3 = dynamics.x_3;             
x_4 = dynamics.x_4;
z_2 = dynamics.z_2;             
z_3 = dynamics.z_3;             
z_4 = dynamics.z_4; 
x_A = dynamics.x_A;             
x_B = dynamics.x_B;             
x_C = dynamics.x_C;
z_A = dynamics.z_A;             
z_B = dynamics.z_B;             
z_C = dynamics.z_C;             
figh = figure;
for i = 1:length(t)
    % delete the previous frame
    clf
    % draw circle at CoG of body 1
    CoG_1 = viscircles([x_1(i),z_1(i)],0.02,'LineStyle','-','Color','b');
    hold on
    CoG_2 = viscircles([x_2(i),z_2(i)],0.02,'LineStyle','-','Color','k');
    CoG_3 = viscircles([x_3(i),z_3(i)],0.02,'LineStyle','-','Color','k');
    CoG_4 = viscircles([x_4(i),z_4(i)],0.02,'LineStyle','-','Color','k');
    % draw line from CoG_1 to top of columns
    r_A1_line = line([x_1(i) x_A(i)],[z_1(i) z_A(i)],'LineStyle','-','Color','b');
    r_B1_line = line([x_1(i) x_B(i)],[z_1(i) z_B(i)],'LineStyle','-','Color','b');
    r_C1_line = line([x_1(i) x_C(i)],[z_1(i) z_C(i)],'LineStyle','--','Color','r');
    % draw line from top of column to masses
    r_2A_line = line([x_A(i) x_2(i)],[z_A(i) z_2(i)],'LineStyle','-','Color','k');
    r_3B_line = line([x_B(i) x_3(i)],[z_B(i) z_3(i)],'LineStyle','-','Color','k');
    r_4C_line = line([x_C(i) x_4(i)],[z_C(i) z_4(i)],'LineStyle','--','Color','r');
    % Decorate the plot
    grid on
    xlabel('Position in x (m)')
    ylabel('Position in y (m)')
    formatSpec = '%.2f';
    title(['Platform at t = ',num2str(t(i),formatSpec),' seconds'])
    axis([-0.5 0.75 -0.5 0.5])
    frameVector(i) = getframe(figh,[10 0 520 420]);
end
myWriter = VideoWriter('test','MPEG-4');
myWriter.FrameRate = (t(end)/t(end))/(t(2)-t(1));
open(myWriter);
writeVideo(myWriter,frameVector);
close(myWriter);