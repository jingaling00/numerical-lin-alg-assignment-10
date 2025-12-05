% QR ALGORITHM 9.6
%
% To obtain the eigenvalues of a symmetric, tridiagonal n by n matrix
%
%          a(1)   b(2)
%          b(2)   a(2)   b(3)
%             .      .      .
%               .      .      .
%                 .      .      .
%                 b(n-1)  a(n-1)  b(n)
%                            b(n)   a(n)
%
% INPUT:   aa(1),...,aa(n) (diagonal of A); bb(2),...,bb(n)
%          (off-diagonal of A); maximum number of iterations NN, 
%          tolerance TOL.
%
% OUTPUT:  Eigenvalues of A or recommended splitting of A, or a 
%          message that the maximum number of iterations was 
%          exceeded.
n = 100;
aa = zeros(n,1);
bb = ones(n-1,1);
alpha = pi;
beta = exp(1);
for i=1:n-1
    if mod(i,2) == 0
        bb(i) = sqrt(i*(n-i));
    else
        bb(i) = sqrt((i+alpha) * (n-i+beta));
    end
end
TOL = 10^(-15);
NN = 10^4;

% compute actual eigenvalues
eigs = [];
counter = 1;
for i=-n/2:n/2
    if i == 0
        continue
    end
    k = abs(i);
    lam = sqrt((2*k + alpha - 1) * (2*k + beta - 1));
    eigs(counter) = sign(i) * lam;
    counter = counter + 1;
end


 TRUE = 1;
 FALSE = 0;
 AA=aa;
 BB=bb.'; 
 BB=[0, BB]; 
 N = length(AA);
 C = zeros(1,N);
 D = zeros(1,N);
 Q = zeros(1,N);
 R = zeros(1,N);
 S = zeros(1,N);
 X = zeros(1,N);
 Y = zeros(1,N);
 Z = zeros(1,N);
 LAM=[]; 
 
 OK = TRUE;

 OUP = 1;
 fprintf(OUP, 'QR METHOD\n\n');
% STEP 1 */
 SHIFT = 0;
 K = 1;
% STEP 2 */
 while K <= NN & OK == TRUE 
 fprintf(OUP, 'Iteration number %d N = %d\n', K, N);
 fprintf(OUP, 'The array A is now as follows:\n');
 fprintf(OUP, 'Diagonal:\n');
 for I = 1 : N 
 fprintf(OUP, ' %11.8f', AA(I));
 end;
 fprintf(OUP, '\nOff diagonal:\n');
 for I = 2 : N 
 fprintf(OUP, ' %11.8f', BB(I));
 end;
 fprintf(OUP, '\n');
% Steps 3-7 test for success  */
% STEP 3  */
 if abs(BB(N)) <= TOL 
 AA(N) = AA(N) + SHIFT;
 fprintf(OUP, 'Eigenvalue = %12.8f\n', AA(N));
 LAM=[LAM, AA(N)]; 
 N = N-1;
 end;
% STEP 4*/
 if abs(BB(2)) <= TOL 
 AA(1) = AA(1)+SHIFT;
 fprintf(OUP, 'Eigenvalue = %12.8f\n', AA(1));
 LAM=[LAM, AA(1)]; 
 N = N-1;
 AA(1) = AA(2);
 for J = 2 : N 
 AA(J) = AA(J+1);
 BB(J) = BB(J+1);
 end;
 end;
% STEP 5  */
 if N == 0 
 OK = FALSE;
 end;
% STEP 6*/
 if N == 1 
 AA(1) = AA(1) + SHIFT;
 fprintf(OUP,'Eigenvalue = %12.8f\n', AA(1));
 LAM=[LAM, AA(1)]; 
 OK = FALSE;
 end;
% STEP 7  */
 if OK == TRUE 
 M = N-1;
 if M >= 2 
 for I = 2 : M 
 if abs(BB(I)) <= TOL 
 OK = FALSE;
 J = I;
 end;
 end;
 if OK == FALSE 
 fprintf(OUP, 'Split the matrix into\n');
 for I = 1 : J-1 
 fprintf(OUP,'%11.8f',AA(I));
 end;
 fprintf(OUP,'\n');
 for I = 2 : J-1 
 fprintf(OUP,'%11.8f',BB(I));
 end;
 fprintf(OUP,'\n and \n');
 for I = J : N 
 fprintf(OUP,'%11.8f',AA(I));
 end;
 fprintf(OUP,'\n');
 for I = J+1 : N 
 fprintf(OUP,'%11.8f',BB(I));
 end;
 fprintf(OUP,'\n');
 end;
 end;
 end;
 if OK == TRUE 
% STEP 8 */
% compute shift */
 B1 = -(AA(N)+AA(N-1));
 C1 = AA(N)*AA(N-1)-BB(N)*BB(N);
 D1 = B1*B1-4*C1;
 if D1 < 0 
 fprintf(OUP, 'Problem with complex roots, D1 = %.8e\n', D1);
 OK = FALSE;
 else
 D1 = sqrt(D1);
%  STEP 9*/
 if B1 > 0 
 X1 = -2*C1/(B1+D1);
 X2 = -(B1+D1)/2;
 else
 X1 = (D1-B1)/2;
 X2 = 2*C1/(D1-B1);
 end;
% if N = 2 then the 2 eigenvalues have been computed */
%  STEP 10  */
 if N == 2 
 X1 = X1+SHIFT;
 X2 = X2+SHIFT;
 fprintf(OUP, 'The last two eigenvalues are: %12.8f%11.8f\n',X1, X2);
 LAM=[LAM, [X1 X2]]; 
 OK = FALSE;
 else
% STEP 11 */
 if abs(AA(N)-X1) > abs(AA(N)-X2) 
 X1 = X2;
 end;
% STEP 12 */
% accumulate shift */
 SHIFT = SHIFT+X1;
% STEP 13*/
% perform shift */
 for I = 1 : N 
 D(I) = AA(I)-X1;
 end;
% STEP 14 and 15 compute R(K) */
% STEP 14 */
 X(1) = D(1);
 Y(1) = BB(2);
% STEP 15 */
 for J = 2 : N 
 Z(J-1) = sqrt((X(J-1)*X(J-1))+(BB(J)*BB(J)));
 C(J) = X(J-1)/Z(J-1);
 S(J) = BB(J)/Z(J-1);
 Q(J-1) = C(J)*Y(J-1)+S(J)*D(J);
 X(J) = C(J)*D(J)-S(J)*Y(J-1);
 if J ~= N 
 R(J-1) = S(J)*BB(J+1);
 Y(J) = C(J)*BB(J+1);
 end;
 end;
 M = N-1;
 MM = N-2;
% Steps 16-18 compute AA(K+1) */
% STEP 16 */
 Z(N) = X(N);
 AA(1) = C(2)*Z(1)+S(2)*Q(1);
 BB(2) = S(2)*Z(2);
% STEP 17 */
 if N > 2 
 for J = 2 : M 
 AA(J) = C(J+1)*C(J)*Z(J)+S(J+1)*Q(J);
 BB(J+1) = S(J+1)*Z(J+1);
 end;
 end;
% STEP 18 */         
 AA(N) = C(N)*Z(N);
 end;
 end;
 end;
% STEP 19 */
 K = K+1;
 end;
% STEP 20 */
 if OK == TRUE & K > NN 
 fprintf(OUP, 'Maximum Number of Iterations Exceeded.\n');
 end;
% the process is complete */

LAM=sort(LAM).'


