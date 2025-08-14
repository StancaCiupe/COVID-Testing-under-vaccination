function [S,TotalV,TotalI_a,TotalI_s,TotalI_v,DailyCases,DailyPos,CumulCases,CumulPos] = VaccineTestingSolver(p)

% Pre-allocation of solution arrays
S =   NaN(1,p.Q+1);
TotalV   =   NaN(1,p.Q+1);
TotalI_a =   NaN(1,p.Q+1);
TotalI_s =   NaN(1,p.Q+1);
TotalI_v =   NaN(1,p.Q+1);
CumulCases =   NaN(1,p.Q+1);
CumulPos   =   NaN(1,p.Q+1);

DailyCases = NaN(1,p.finalTime);
DailyPos   = NaN(1,p.finalTime);
                              
I_a   = NaN(p.K+1,p.Q+1);
I_s   = NaN(p.K+1,p.Q+1);
I_v   = NaN(p.K+1,p.Q+1);
V     = NaN(p.K+1,p.Q+1);

% Pre-allocation of age and time dependent function arrays
rho_a   = NaN(p.K+1,p.Q);
rho_s   = NaN(p.K+1,p.Q);
rho_v   = NaN(p.K+1,p.Q);

lambda_a = NaN(p.K+1);
lambda_s = NaN(p.K+1);
lambda_v = NaN(p.K+1);
etafunction= NaN(p.K+1);

% Initial conditions
S(1) = p.S0;
TotalV(1) = p.V0;
CumulCases(1) = p.I0;
CumulPos(1)   = 0;
DailyCases(1) = p.I0;
DailyPos      = 0;

I_a   = NaN(p.K+1,p.Q+1);
I_s   = NaN(p.K+1,p.Q+1);
I_v   = NaN(p.K+1,p.Q+1);
V     = NaN(p.K+1,p.Q+1);

% Initial conditions for Infection class, age-dependent
I_a(1,1) = (1-p.f)*p.I0/p.dtau;
I_s(1,1) = p.f*p.I0/p.dtau;
I_v(1,1) = 0; 
V(1,1) = p.V0/p.dtau; 

for j = 2:p.K+1         
    I_a(j,1)=0;
    I_s(j,1)=0;
    I_v(j,1)=0;
    V(j,1)=0;
end

TotalI_a(1) =  sum(I_a(:,1));
TotalI_s(1) =  sum(I_s(:,1));
TotalI_v(1) =  sum(I_v(:,1));

% Define force of infection multiplier functions (lambda_a, lambda_s and lambda_v)
% Also defining vaccine effectiveness multiplier function

for k=1:(p.K+1)
    if ((k >= floor(p.tau_2a/p.dtau)) && (k<= floor(p.tau_3a/p.dtau)))
        lambda_a(k)=p.gamma;
    else lambda_a(k)=0;
    end 
    if ((k >= floor(p.tau_2s/p.dtau)) && (k<= floor(p.tau_3s/p.dtau)))
        lambda_s(k)=1;
    else lambda_s(k)=0;
    end
    if ((k >= floor(p.tau_2v/p.dtau)) && (k<= floor(p.tau_3v/p.dtau)))
        lambda_v(k)=p.gamma;
    else lambda_v(k)=0;
    end
    if ((k <= floor(p.vtime1/p.dtau)))
        etafunction(k)=0;
    elseif (k <= floor(p.vtime2/p.dtau))
        etafunction(k)=p.eta1;
    else etafunction(k)=p.eta2;
    end
end



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
% Numerical integration of the iterated system %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 

% Multiplicative factors for loss to death during either a time step,
%    or during the testing delay

testloss_a = exp(-(p.mu+p.m_a)*p.testingDelay);  % death of infected patients
                                                  % during PCR testing delay
testloss_s = exp(-(p.mu+p.m_s)*p.testingDelay);   % death of infected patients
                                                  % during PCR testing delay
testloss_v = exp(-(p.mu+p.m_v)*p.testingDelay);   % death of infected patients
                                                  % during PCR testing delay                                                  % during Antigen testing delay
steploss_a = exp(-(p.mu+p.m_a)*p.dtau);           % death of infected patients
                                                  % during a time step
steploss_s = exp(-(p.mu+p.m_s)*p.dtau);           % death of infected patients
                                                  % during a time step
steploss_v = exp(-(p.mu+p.m_v)*p.dtau);           % death of infected patients
                                                  % during a time step
% Initializing the Daily Case Counters

DailyPosCount=0; % integrates the number of new detected cases each day
DailyNewCount=0; % integrates the number of new cases each day

for q=1:p.Q         % time steps
   
    InfInt=0;        % integrates new infections over age classes
    DetInt=0;        % integrates new quarantines over age classes
    VaccInt1=0;
    VaccInt2=0;
    
    % Calculate the testing rates for this time point, all ages
   
    % Assuming a random testing rate over all populations
    current_pop=S(q)+p.dtau*(sum(I_a(:,q))+sum(I_s(:,q))+sum(I_v(:,q))+sum(V(:,q)));
    rho_current = -log(1-p.capacity/current_pop);
    
    % If either capacity exceeds the population, this number will be complex or
    % -Inf, which will then be relabeled as NaN for later processing.
    if (~isreal(rho_current))|(rho_current==-Inf)
        rho_current=NaN;
    end
    
    % restricting the testing to be successful only for ages of infection
    % within the range determined by the test sensitivity
    for k=1:(p.K+1)
        if (k >= floor(p.tau_1a/p.dtau)) && (k<= floor(p.tau_4a/p.dtau))
            rho_a(k,q)=rho_current;
        else rho_a(k,q)=0;
        end 
        if (k >= floor(p.tau_1s/p.dtau)) && (k<= floor(p.tau_4s/p.dtau))
            rho_s(k,q)=rho_current;
        else rho_s(k,q)=0;
        end 
        if (k >= floor(p.tau_1v/p.dtau)) && (k<= floor(p.tau_4v/p.dtau))
            rho_v(k,q)=rho_current;
        else rho_v(k,q)=0;
        end 
    end
    
    % Updating infect ages classes other than the first,
    % both symptomatic and asymptomatic patients
    for k=1:p.K
        
        % carrying forward empty age classes
        if (I_a(k,q)==0) && (I_s(k,q)==0) && (I_v(k,q)==0)
            I_a(k+1,q+1)=0;
            I_s(k+1,q+1)=0;
            I_v(k+1,q+1)=0;
            continue;
        end
        
        % Define the number of time steps for testing delay
        L=floor(p.testingDelay/p.dtau);
        
        % Calculate the number removed from the current age class by tests
        % conducted L times steps prior
        
        if (k <= L) | (q <= L)
            omega_a=0;
            omega_s=0;
            omega_v=0;
        else
            omega_a=rho_a(k-L,q-L)*I_a(k-L,q+1-L)*testloss_a;
            omega_s=rho_s(k-L,q-L)*I_s(k-L,q+1-L)*testloss_s;
            omega_v=rho_v(k-L,q-L)*I_v(k-L,q+1-L)*testloss_v;
        end
        
        if (I_a(k,q)==0)
            I_a(k+1,q+1)=0;
            omega_a=0;
        else
            % Moving a population to the next age, next time step, using an implicit scheme 
            I_a(k+1,q+1) = I_a(k,q)*steploss_a-(omega_a/(p.mu+p.m_a))*(1-steploss_a);
            % If the detection rate had been NaN, the entire population
            % segment gets a positive test result, leaving the class
            if (I_a(k+1,q+1)<0) | (isnan(I_a(k+1,q+1)))
                I_a(k+1,q+1)=0;
                omega_a=I_a(k,q)*steploss_a;
            end
        end
        if (I_s(k,q)==0)
            I_s(k+1,q+1)=0;
            omega_s=0;
        else     
            % Moving a population to the next age, next time step, using an implicit scheme 
            I_s(k+1,q+1) = I_s(k,q)*steploss_s-(omega_s/(p.mu+p.m_s))*(1-steploss_s);
            % If the detection rate had been NaN, the entire population
            % segment gets a positive test result, leaving the class
            if I_s(k+1,q+1)<0 | (isnan(I_s(k+1,q+1)))
               I_s(k+1,q+1)=0;
               omega_s=I_s(k,q)*steploss_s;
            end
        end 
        if (I_v(k,q)==0)
            I_v(k+1,q+1)=0;
            omega_v=0;
        else     
            % Moving a population to the next age, next time step, using an implicit scheme 
            I_v(k+1,q+1) = I_v(k,q)*steploss_v-(omega_v/(p.mu+p.m_v))*(1-steploss_v);
            % If the detection rate had been NaN, the entire population
            % segment gets a positive test result, leaving the class
            if I_v(k+1,q+1)<0 | (isnan(I_v(k+1,q+1)))
               I_v(k+1,q+1)=0;
               omega_v=I_v(k,q)*steploss_v;
            end
        end 
        
        % New detections from the current age class are added to the total
        % detections for this time step
        DetInt=DetInt+p.dtau*(omega_a+omega_s+omega_v);
        
        % New infections caused by this age class added to the overall infection integral 
        InfInt=InfInt+p.dtau*(lambda_a(k+1)*I_a(k+1,q+1)+lambda_s(k+1)*I_s(k+1,q+1));
        InfInt=InfInt+p.dtau*(lambda_v(k+1)*I_v(k+1,q+1));
        
    end

    % Update the Susceptible class (implicit scheme)
    
    S(q+1)=(S(q)+p.b*p.dt)/(1+p.dt*(p.mu+p.pv+p.beta*InfInt));
    
    % Update all vaccination age classes in v
  
    for k=1:p.K
        if V(k,q)==0
            V(k+1,q+1)=0;
        else
            V(k+1,q+1)=V(k,q)*exp(-(p.mu+p.beta*(1-etafunction(k))*InfInt)*p.dtau);
        end
        if (k+1)<=floor(p.ctdowntime/p.dtau)
            VaccInt1=VaccInt1+(1-etafunction(k+1))*V(k+1,q+1)*p.dtau;
        else VaccInt2=VaccInt2+(1-etafunction(k+1))*V(k+1,q+1)*p.dtau;
        end
    end
    
    V(1,q+1)=p.pv*S(q);
    
    % Update first infection age-class
    
    I_a(1,q+1)=(1-p.f)*p.beta*(S(q+1)+VaccInt1)*InfInt;
    I_s(1,q+1)=p.f*p.beta*(S(q+1)+VaccInt1)*InfInt;
    I_v(1,q+1)= p.beta*VaccInt2*InfInt;
    
    % Increment the Daily Counts of new infections and new detections
    DailyPosCount = DailyPosCount+DetInt*p.dt;
    DailyNewCount = DailyNewCount+p.beta*(S(q+1)+VaccInt1)*InfInt*p.dt;
    DailyNewCount = DailyNewCount+p.beta*VaccInt2*InfInt*p.dt;
    
    if (mod(q,10) == 0)
        DailyPos(floor(q/10))=DailyPosCount;
        DailyCases(floor(q/10))=DailyNewCount;
        DailyPosCount=0;
        DailyNewCount=0;
    end
    
    
    % Update the total number of infections
    
   
    CurrentI_a(q+1)=p.dtau*sum(I_a(1:p.ClassEnd,q+1));
    CurrentI_s(q+1)=p.dtau*sum(I_s(1:p.ClassEnd,q+1));
    
    InfEndAge = floor(p.InfDuration/p.dtau);
    
    TotalV(q+1)   =   p.dtau*sum(V(:,q+1));
    TotalI_a(q+1) =   p.dtau*sum(I_a(1:InfEndAge,q+1));
    TotalI_s(q+1) =   p.dtau*sum(I_s(1:InfEndAge,q+1));
    TotalI_v(q+1) =   p.dtau*sum(I_v(1:InfEndAge,q+1));
    CumulCases(q+1)  =  CumulCases(q)+(I_a(1,q+1)+I_s(1,q+1)+I_v(1,q+1))*p.dt;
    CumulPos(q+1)    =  CumulPos(q)+DetInt*p.dtau;

    
end


end
