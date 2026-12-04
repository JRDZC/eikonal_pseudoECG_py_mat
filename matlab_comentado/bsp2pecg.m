function pECG = bsp2pecg( BSP )
% Parte final de computePECG: de potenciales en los 10 electrodos a 12 derivaciones.
  BSP(:,4) = NaN;
  I   = BSP(:,1) - BSP(:,2);
  II  = BSP(:,3) - BSP(:,2);
  III = BSP(:,3) - BSP(:,1);
  BSP = BSP - mean( BSP(:,[1 2 3]) ,2);
  pECG = [ I , II , III , BSP(:,2)*3/2 , BSP(:,1)*3/2 , BSP(:,3)*3/2 , BSP(:,5:10) ];
end