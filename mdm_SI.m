% --- Title: Mutual dipole magentization ---- %
% ---      Author: Lucas H. P. Cunha     -----%
% ---     ISMSM/NIST Postdoc Fellow      -----%
% ---        Georgetown University       -----%
% ---             January 2026           -----%

clear all
clc

%Study parameters
a = 1.4*10^-6; %particle radius
v = 4/3*pi*a^3; %particle volume
mu0 = 4*pi*10^-7; %mag permeability free space
perp = 1; %control the filed direction
theta = perp*pi/2; % mag filed orientation
aH0 = 1000; %magnetic filed intensity
H0 = aH0*[cos(theta); sin(theta); 0]; %mag field vector
I = [1 0 0; 0 1 0; 0 0 1]; %idendity tensor
kBT = 290*1.38*10^-23; %thermal energy
x_lim = 5; %limit for particle dislocation
chi_eff = [0.5 1 1.5 2]; %defining the vlaues of \chi_eff to be studieds

% Organizing the particles structures in a cubic lattice
nrow = 1; %number of particles defining the lenght of the cubic structure
N = nrow^3; %total number of particles
count = 0;%counter for number of particles
for ii=1:nrow
    for jj=1:nrow
        for kk=1:nrow
            count = count +1;
            xb(count,1) = -(ii-1)*2*a;
            xb(count,2) = (jj-1)*2*a;
            xb(count,3) = (kk-1)*2*a;
        end
    end
end
N=count

%loop over the different chi_eff to be studied
for j=1:length(chi_eff)
    %calculating \chi
    chi = chi_eff(j)*v ;
    i = 0; %counter
    %loop for particles dislocation
    for d=-a/30:a/30:x_lim*a
        if(d == x_lim*a)
            d = 1000*a;
        end
        i = i + 1; %counting cases
        %probe particle position
        ip = (nrow^2+1)/2; %probe particle #
        xb(ip,1) = d; xb(ip,2) = xb(ip,2); xb(ip,3) = xb(ip,3);
        % --- Solving the MDM problem
        %building the linear system and calculating the Green's functions
        for b1=1:N %outer loop over particles
            for b2=1:N %inner loop over particles
                if (b1 == b2)
                    Mat(3*(b1-1)+1:3*(b1-1)+3, 3*(b2-1)+1:3*(b2-1)+3) = I;
                    vec_b(3*(b1-1)+1:3*(b1-1)+3) = H0*chi;
                    G(b1,b2,1:3,1:3) = 0;
                end
                if (b1 ~= b2)
                    %calculate relative distance
                    r = [xb(b1,1)-xb(b2,1); xb(b1,2)-xb(b2,2); xb(b1,3)-xb(b2,3)];
                    %distance absolute value
                    db = norm(r);
                    %computing the Green's function
                    rr(1,1) = r(1)*r(1); rr(1,2) = r(1)*r(2); rr(1,3) = r(1)*r(3);
                    rr(2,1) = r(2)*r(1); rr(2,2) = r(2)*r(2); rr(2,3) = r(2)*r(3);
                    rr(3,1) = r(3)*r(1); rr(3,2) = r(3)*r(2); rr(3,3) = r(3)*r(3);
                    G(b1,b2,1:3,1:3) = (3*rr/db^5 - I/db^3)/(4*pi);
                    %building the grand magnetization matrix
                    Mat(3*(b1-1)+1:3*(b1-1)+3, 3*(b2-1)+1:3*(b2-1)+3) = -G(b1,b2,1:3,1:3)*chi;
                end
            end
        end
        %solving for the magnetization
        % m = lu_solve(Mat,vec_b'); %LU factorization built in MATLAB (not compiled)
        m = Mat\vec_b'; %solve linear system using a LAPACK package
        %Initiating the potential
        Un(j,i) = 0;
        %calculating MDM potential
        for b1=1:N
            %getting the particle magnetization
            mb1(1:3,1) = (m(3*(b1-1)+1:3*(b1-1)+3));
            %computing the potential
            Un(j,i) = Un(j,i) - mb1'*H0/2 + chi*H0'*H0/2 ;
        end

        % --- Solving DM potential
        Uoi = 0; %Initiating the potential
        for b1=1:N-1
            for b2=b1+1:N
                %calculate the magnetzaion of the two particles in the pair
                clear mb1; clear mb2;
                mb1 = chi*H0;
                mb2 = chi*H0;
                %computing the potential
                Uoi = Uoi -mb2'*(reshape(G(b1,b2,:,:),3,3)*mb1);
            end
        end
        Uo(j,i) = Uoi;

        % --- Potential by the expansion
        % %Initiating the potential
        Ua(j,i) = 0;
        % --- PARAMETERS ---
        tol     = 1e-3;
        maxIter = 100;
        % --- INITIALIZATION ---
        v_prev = zeros(N,3);
        for b = 1:N
            v_prev(b,:) = H0(:).';  % v^(0) = H0
        end
        H_total = v_prev;            % accumulate H = sum v^(n)
        for b1 = 1:N
            for b2 = 1:N
                Ua(j,i) = Ua(j,i) - 0.5*chi^2*H0'*(reshape(G(b1,b2,:,:),3,3)*v_prev(b2,:)');
            end
        end
        % --- RECURSIVE ITERATION ---
        for n = 1:maxIter
            U_old = Ua(j,i);
            v_new = zeros(N,3);
            for b2 = 1:N
                for b3 = 1:N
                    v_new(b2,:) = v_new(b2,:) + ...
                        chi * (reshape(G(b2,b3,:,:),3,3) * v_prev(b3,:)')';
                end
            end
            % accumulate full field
            H_total = H_total + v_new;
            for b1 = 1:N
                for b2 = 1:N
                    Ua(j,i) = Ua(j,i) - 0.5*chi^2*H0'*(reshape(G(b1,b2,:,:),3,3)*v_new(b2,:)');
                end
            end
            % convergence based on field norm
            err = abs(Ua(j,i)-U_old)/abs(Ua(j,i));
            if err < tol
                break
            end
            v_prev = v_new;
        end
        n;

        Un(j,i) = Un(j,i)*mu0;
        Uo(j,i) = Uo(j,i)*mu0;
        Ua(j,i) = Ua(j,i)*mu0;

        %Calculating force
        Fm(1:N,1:3) = 0;
        Fm_dm(1:N,1:3) = 0;
        for b1=1:N-1
            for b2=b1+1:N
                if (b1 ~= b2)
                    r = [xb(b1,1)-xb(b2,1); xb(b1,2)-xb(b2,2); xb(b1,3)-xb(b2,3)];
                    db = norm(r);

                    m1(1:3) = m(3*(b1-1)+1:3*(b1-1)+3)';
                    m2(1:3) = m(3*(b2-1)+1:3*(b2-1)+3);

                    m1_dm(1:3) = chi*H0;
                    m2_dm(1:3) = chi*H0;

                    rr(1,1) = r(1)*r(1); rr(1,2) = r(1)*r(2); rr(1,3) = r(1)*r(3);
                    rr(2,1) = r(2)*r(1); rr(2,2) = r(2)*r(2); rr(2,3) = r(2)*r(3);
                    rr(3,1) = r(3)*r(1); rr(3,2) = r(3)*r(2); rr(3,3) = r(3)*r(3);

                    G(1:3,1:3) = (3*rr/db^5 - I/db^3)/(4*pi);

                    m1r = m1(1)*r(1)+m1(2)*r(2)+m1(3)*r(3);
                    m2r = m2(1)*r(1)+m2(2)*r(2)+m2(3)*r(3);
                    m1m2r = (m2(1)*m1(1)+m2(2)*m1(2)+m2(3)*m1(3))*r';
                    m1rm2rr = (m1r)*(m2r)*r';

                    m1r_dm = m1_dm(1)*r(1)+m1_dm(2)*r(2)+m1_dm(3)*r(3);
                    m2r_dm = m2_dm(1)*r(1)+m2_dm(2)*r(2)+m2_dm(3)*r(3);
                    m1m2r_dm = (m2_dm(1)*m1_dm(1)+m2_dm(2)*m1_dm(2)+m2_dm(3)*m1_dm(3))*r';
                    m1rm2rr_dm = (m1r_dm)*(m2r_dm)*r';

                    FT(1:3) = 3*mu0/(4*pi*db^5)*( (m1r)*m2 + (m2r)*m1 + (m1m2r) - (5*(m1rm2rr/db^2)));
                    Fm(b1,1:3)=Fm(b1,1:3) + FT;
                    Fm(b2,1:3)=Fm(b2,1:3) - FT;

                    FT_dm(1:3) = 3*mu0/(4*pi*db^5)*( (m1r_dm)*m2_dm + (m2r_dm)*m1_dm + (m1m2r_dm) - (5*(m1rm2rr_dm/db^2)));
                    Fm_dm(b1,1:3)=Fm_dm(b1,1:3) + FT_dm;
                    Fm_dm(b2,1:3)=Fm_dm(b2,1:3) - FT_dm;
                end
            end
        end

        err_dm(j,i) = abs((Un(j,i)-Uo(j,i))/Un(j,i))*100;
        % err_a(j,i) = abs((Un(j,i)-Ua(j,i))/Un(j,i))*100;
        x(i) = d;

        if (i ~= 1)
            dUn(j,i) = -(Un(j,i)-Un(j,i-1))/(x(i)-x(i-1));
            dUo(j,i) = -(Uo(j,i)-Uo(j,i-1))/(x(i)-x(i-1));
            Ferr(j,i) = abs((dUn(j,i)-dUo(j,i))/dUo(j,i))*100;
        else
            dUn(j,i) = 0;
            dUo(j,i) = 0;
            Ferr(j,i) = 0;
        end

        f(j,i) = Fm(ip,1);
        f_dm(j,i) = Fm_dm(ip,1);

    end

end

Uo(1,:) = Uo(1,:)-Uo(1,end);
Uo(2,:) = Uo(2,:)-Uo(2,end);
Uo(3,:) = Uo(3,:)-Uo(3,end);
Uo(4,:) = Uo(4,:)-Uo(4,end);
Un(1,:) = Un(1,:)-Un(1,end);
Un(2,:) = Un(2,:)-Un(2,end);
Un(3,:) = Un(3,:)-Un(3,end);
Un(4,:) = Un(4,:)-Un(4,end);
% Ua(1,:) = Ua(1,:)-Ua(1,end);
% Ua(2,:) = Ua(2,:)-Ua(2,end);
% Ua(3,:) = Ua(3,:)-Ua(3,end);
% Ua(4,:) = Ua(4,:)-Ua(4,end);

figure (1)
plot(x/a,(Uo(1,:))/(mu0*aH0^2*a^3) , '--' , 'LineWidth', 2, 'Color',[0 0 0])
hold on
plot(x/a,(Uo(2,:))/(mu0*aH0^2*a^3), '--','LineWidth', 2, 'Color',[1 0 0])
hold on
plot(x/a,(Uo(3,:))/(mu0*aH0^2*a^3), '--', 'LineWidth', 2, 'Color',[0 0.6 0])
hold on
plot(x/a,(Uo(4,:))/(mu0*aH0^2*a^3), '--', 'LineWidth', 2, 'Color',[0 0 1])
hold on
plot(x/a,(Un(1,:))/(mu0*aH0^2*a^3) , 'LineWidth', 2, 'Color',[0 0 0])
hold on
plot(x/a,(Un(2,:))/(mu0*aH0^2*a^3),  'LineWidth', 2, 'Color',[1 0 0])
hold on
plot(x/a,(Un(3,:))/(mu0*aH0^2*a^3),  'LineWidth', 2, 'Color',[0 0.6 0])
hold on
plot(x/a,(Un(4,:))/(mu0*aH0^2*a^3),  'LineWidth', 2, 'Color',[0 0 1])
hold on
% plot(x/a,(Ua(1,:))/(mu0*aH0^2*a^3),  'LineWidth', 2, 'Color',[0 0 0])
% hold on
% plot(x/a,(Ua(2,:))/(mu0*aH0^2*a^3), 'LineWidth', 2, 'Color',[1 0 0])
% hold on
% plot(x/a,(Ua(3,:))/(mu0*aH0^2*a^3),  'LineWidth', 2, 'Color',[0 0.6 0])
% hold on
% plot(x/a,(Ua(4,:))/(mu0*aH0^2*a^3), 'LineWidth', 2,'Color',[0 0 1])
% hold on

xlim([0 x_lim])
ax = gca;
ax.FontSize = 22;
xlabel('x/a','FontSize',30)
ylabel('(U-U_{\infty})/(\mu_0 H_0^2 a^3)','FontSize',30)
ax.LineWidth = 2;

if(perp ==1 )
    handaxes2 = axes('position', [0.58 0.58 0.30 0.30]);
else
    handaxes2 = axes('position', [0.58 0.3 0.30 0.30]);
end

plot(x/a,err_dm(1,:),  '-','LineWidth', 2, 'Color',[0 0 0])
hold on
plot(x/a,err_dm(2,:) , '-', 'LineWidth', 2, 'Color',[1 0 0])
hold on
plot(x/a,err_dm(3,:),  '-','LineWidth', 2, 'Color',[0 0.6 0])
hold on
plot(x/a,err_dm(4,:),  '-','LineWidth', 2, 'Color',[0 0 1])
hold on
% plot(x/a,err_a(1,:), '-', 'LineWidth', 2, 'Color',[0 0 0])
% hold on
% plot(x/a,err_a(2,:) , '-', 'LineWidth', 2, 'Color',[1 0 0])
% hold on
% plot(x/a,err_a(3,:), '-', 'LineWidth', 2, 'Color',[0 0.6 0])
% hold on
% plot(x/a,err_a(4,:), '-', 'LineWidth', 2, 'Color',[0 0 1])

ax = gca;
ax.FontSize = 18;
xlabel('x/a','FontSize',25)
ylabel('err %','FontSize',25)
% legend('err(%)', 'Location','southwest', 'EdgeColor','none')
xlim([0 x_lim])
ax.LineWidth = 2;

if(perp ==1 )
    saveas(gcf,'u-vs-x-perp.pdf')
else
    saveas(gcf,'u-vs-x-parallel.pdf')
end

figure (2)
plot(x/a,dUn(1,:)/(mu0*aH0^2*a^2) , 'LineWidth', 2, 'Color',[0 0 0])
hold on
plot(x/a,dUn(2,:)/(mu0*aH0^2*a^2),  'LineWidth', 2, 'Color',[1 0 0])
hold on
plot(x/a,dUn(3,:)/(mu0*aH0^2*a^2),  'LineWidth', 2, 'Color',[0 0.6 0])
hold on
plot(x/a,dUn(4,:)/(mu0*aH0^2*a^2),  'LineWidth', 2, 'Color',[0 0 1])
hold on
% % plot(x/a,f(1,:),  'o',  'MarkerSize',10, 'MarkerEdgeColor','black', 'LineWidth', 2 'Color',[0 0 0])
% plot(x(3:20:end)/a,f(1,3:20:end)/(mu0*aH0^2*a^2),  'o',  'MarkerSize',6, 'LineWidth', 2, 'Color',[0 0 0])
% hold on
% plot(x(3:20:end)/a,f(2,3:20:end)/(mu0*aH0^2*a^2),  'o',  'MarkerSize',6, 'LineWidth', 2, 'Color',[1 0 0])
% hold on
% plot(x(3:20:end)/a,f(3,3:20:end)/(mu0*aH0^2*a^2),  'o',  'MarkerSize',6, 'LineWidth', 2, 'Color',[0 0.6 0])
% hold on
% plot(x(3:20:end)/a,f(4,3:20:end)/(mu0*aH0^2*a^2),  'o',  'MarkerSize',6, 'LineWidth', 2, 'Color',[0 0 1])
% hold on
% % plot(x/a,Uo(1,:)/kBT, '--', 'LineWidth', 2, 'Color',[0 0 0])
% plot(x/a,f(1,:),  'o',  'MarkerSize',10, 'MarkerEdgeColor','black', 'LineWidth', 2 'Color',[0 0 0])
% plot(x(3:20:end)/a,f_dm(1,3:20:end)/(mu0*aH0^2*a^2),  'o',  'MarkerSize',6, 'LineWidth', 2, 'Color',[0 0 0])
% hold on
% plot(x(3:20:end)/a,f_dm(2,3:20:end)/(mu0*aH0^2*a^2),  'o',  'MarkerSize',6, 'LineWidth', 2, 'Color',[1 0 0])
% hold on
% plot(x(3:20:end)/a,f_dm(3,3:20:end)/(mu0*aH0^2*a^2),  'o',  'MarkerSize',6, 'LineWidth', 2, 'Color',[0 0.6 0])
% hold on
% plot(x(3:20:end)/a,f_dm(4,3:20:end)/(mu0*aH0^2*a^2),  'o',  'MarkerSize',6, 'LineWidth', 2, 'Color',[0 0 1])
% hold on
% plot(x/a,Uo(1,:)/kBT, '--', 'LineWidth', 2, 'Color',[0 0 0])
plot(x/a,dUo(1,:)/(mu0*aH0^2*a^2) , '--' , 'LineWidth', 2, 'Color',[0 0 0])
hold on
plot(x/a,dUo(2,:)/(mu0*aH0^2*a^2), '--','LineWidth', 2, 'Color',[1 0 0])
hold on
plot(x/a,dUo(3,:)/(mu0*aH0^2*a^2), '--', 'LineWidth', 2, 'Color',[0 0.6 0])
hold on
plot(x/a,dUo(4,:)/(mu0*aH0^2*a^2), '--', 'LineWidth', 2, 'Color',[0 0 1])
hold on

% axis([10 2000000 1 10000])
ax = gca;
ax.FontSize = 22;
xlabel('x/a','FontSize',30)
ylabel('F/(\mu_0 H_0^2 a^2)','FontSize',30)
xlim([0 x_lim])
ax.LineWidth = 2;


if(perp ==1 )
    saveas(gcf,'f-vs-x-perp.pdf')
else
    saveas(gcf,'f-vs-x-parallel.pdf')
end


function [L,U,P] = lu_factor(A)

n = size(A,1);

% Initialize
L = eye(n);
U = A;
P = eye(n);

for k = 1:n-1

    % ----- Pivoting -----
    [~,p] = max(abs(U(k:n,k)));
    p = p + k - 1;

    if p ~= k
        % swap rows in U
        U([k p],k:n) = U([p k],k:n);

        % swap rows in P
        P([k p],:) = P([p k],:);

        % swap rows in L (only columns 1:k-1)
        if k > 1
            L([k p],1:k-1) = L([p k],1:k-1);
        end
    end

    % ----- Elimination -----
    for i = k+1:n
        L(i,k) = U(i,k) / U(k,k);
        U(i,k:n) = U(i,k:n) - L(i,k)*U(k,k:n);
    end
end
end

function y = forward_substitution(L,b)

n = length(b);
y = zeros(n,1);

for i = 1:n
    y(i) = b(i) - L(i,1:i-1)*y(1:i-1);
end
end


function x = back_substitution(U,y)

n = length(y);
x = zeros(n,1);

for i = n:-1:1
    x(i) = (y(i) - U(i,i+1:n)*x(i+1:n)) / U(i,i);
end
end


function x = lu_solve(A,b)

[L,U,P] = lu_factor(A);

% Apply permutation
Pb = P*b;

% Solve Ly = Pb
y = forward_substitution(L,Pb);

% Solve Ux = y
x = back_substitution(U,y);
end



