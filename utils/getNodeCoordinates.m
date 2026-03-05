function [x,y]=getNodeCoordinates(nv)
center=[0,0];
theta=linspace(0,2*pi,nv+1);
rho=ones(1,nv+1);
[X,Y] = pol2cart(theta',rho');
X=X+center(1);
Y=Y+center(2);
x=X(1:end-1)*10;
y=Y(1:end-1)*10;
end
