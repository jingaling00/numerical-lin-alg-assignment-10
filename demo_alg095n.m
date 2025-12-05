% HOUSEHOLDER'S ALGORITHM 9.5
%
% To obtain a symmetric tridiagonal matrix H=H(n-1) similar
% to the symmetric matrix A = H(1) by an orthonal matrix P=P(n-1), 
% construct the matrices H(2),H(3),...,H(n-1) and P(2),...,P(n-1)
%
% INPUT:  matrix A
%
% OUTPUT:  matrices H, P 
A = [    93    -35    215    -82    -18     31    -67     59   ;
   -37    -44     86    -27    -40     11    -32     11   ;
    81     17     95    -45     11     20    -22     37   ;
    -9    -58    142    -41    -42     17    -50     25   ;
  -157     79    -417    158     46    -59    133    -110   ;
   -19    -47     69    -10    -26    3    -27      6   ;
   305     88    210    -112     79     46    -41    103   ;
  -170     40     -382    154     28    -62    112    -111
     ];


 N = length(A);
 P=eye(N);
 U = zeros(1,N);
 UP = zeros(1,N);
 V = zeros(1,N);
 Z = zeros(1,N);
 Y = zeros(1,N); % MODIFICATION
 
 H=A; 

% don't need this symmetry check anymore
%
% for I = 1 : N 
% for J = I+1 : N 
% if A(J,I) ~= A(I,J)
  %  fprintf(1,'input matrix A not symmetric')
 %   return 
% end   
% end;
% end;
 
% STEP 1
 for K = 1 : N-2 
 Q = 0;
 KK = K+1;
% STEP 2
 for I = KK : N 
 Q = Q+H(I,K)*H(I,K);
 end;
% STEP 3
% S is used in place of -alpha.
 if abs(H(K+1,K)) <= 1.0e-20 
 S = sqrt(Q);
 else
 S = sign(H(K+1,K))*sqrt(Q);
 end;
% STEP 4
 RSQ = (S+H(K+1,K))*S;
% STEP 5
 V(K) = 0;
 V(K+1) = H(K+1,K)+S;
 for J = K+2 : N 
 V(J) = H(J,K);
 end;
% STEP 6
 for J = 1 : N 
 U(J) = 0;
 Y(J) = 0; % MODIFIFCATION
 for I = KK : N 
 U(J) = U(J)+H(J,I)*V(I);
 Y(J) = Y(J) + H(I,J)*V(I); % MODIFICATION
 end;
 U(J) = U(J)/RSQ;
 Y(J) = Y(J)/RSQ; % MODIFICATION
 end;
 % STEP 6P
 for J = 1 : N
 UP(J)=0;
 for I = KK : N
 UP(J) = UP(J)+P(J,I)*V(I); 
 end
 UP(J)= UP(J)/RSQ; 
 end
% STEP 7
 PROD = 0;
 for I = K+1 : N 
 PROD = PROD + V(I)*U(I);
 end;
% STEP 8
 for J = 1 : N 
 Z(J) = U(J) - PROD*V(J)/RSQ; % MODIFICATION
 end;
% STEP 9
 for L = K+1 : N
% STEP 10
 for J = 1 : K
 H(J,L) = H(J,L)-V(L)*Z(J); % MODIFICATION
 H(L,J) = H(L,J)-Y(J)*V(L); % MODIFICATION
 end;
% STEP 11
for J = K+1 : N % MODIFICATION
 H(J,L) = H(J,L) - Z(J)*V(L) - Y(L)*V(J); % MODIFICATION
 end;
 end
% STEP 9P
 for L = 1 : N
 for J = K+1 : N
 P(L,J) = P(L,J) - UP(L)*V(J);     
 end    
 end
 end
 



H
P

 
 
 
