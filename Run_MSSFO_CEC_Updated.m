function Run_MSSFO_CEC_Updated(runs, fhd, dim, fistar)

Rand_Seeds=load('input_data\Rand_Seeds.txt');
Alg_Name = '_MSSFO_';

if dim ==10
    maxgen = 45000;      %3334;      %10dim --> 3334 iterations, 30dim-->10000
    max_nfes = 900000;
    epsilon = 1/900000;       % for 100000, 10000, 1000 iterations
                             % --> 0.000005, 0.00005, 0.0005
                             % 2000 --> 0.00025
else 
     maxgen = 50000;
     max_nfes = 1000000;
     epsilon = 1/1000000;
end 

RecordFEsFactor = zeros(16, 1);
for i = 0:15
    RecordFEsFactor(i + 1) = round(dim ^ ((i / 5) - 3) * max_nfes);
end

progress = numel(RecordFEsFactor);
val_2_reach = 10^(-8);
ub=100;
lb=-100;
num_prbs = 10;
A = 4.0;
umin = 0.4;
umax = 0.9;

lu = [-100 * ones(1, dim); 100 * ones(1, dim)];

for func = 1:12
    
alpha = 0.01;   %best so far is 0.05 with beta 0.4
for xy=1:1
beta = 0.2;
for ab=1:1

    for b=2:2  %parameter a in algorithm is b here

   optimum = fistar(func);
   %% Record the best results
        outcome = [];
        N = 20;            %pop_size for SF
        sPop = N*3;             % sardine pop
        
        fprintf('\n-------------------------------------------------------\n')
        fprintf('Function = %d, Dimension size = %d\n', func, dim)
        
        allerrorvals = zeros(progress, runs);
        eval(['load input_data/shift_data_' num2str(func) '.txt']);
        eval(['O=shift_data_' num2str(func) '(1,1:dim);']);
        
        for run_id = 1 : runs
       
        run_funcvals = [];
        
        rng(Rand_Seeds(mod(dim * func+ run_id, length(Rand_Seeds))),'twister');
       
        
        X = repmat(lu(1, :), N, 1) + rand(N, dim) .* (repmat(lu(2, :) - lu(1, :), N, 1));
        X2 = repmat(lu(1, :), sPop, 1) + unifrnd(0,1,sPop, dim) .* (repmat(lu(2, :) - lu(1, :), sPop, 1));
        
        fitness = feval(fhd,X',func);  %sailfish fitness
        fitness = fitness';
        
        fitness2 = feval(fhd,X2',func);         %sardine fitness
        fitness2 = fitness2';
        
        [bestfitness, bestindex] = min(fitness);
        gbest = X(bestindex, :);              
        fitnessgbest = bestfitness;     
        
        [bestfitness2, bestindex2] = min(fitness2);
        gbest2 = X2(bestindex2, :);             
        fitnessgbest2 = bestfitness2;   
        
        run_funcvals = [run_funcvals;ones(N,1)*fitnessgbest];
      
        %% Main MSSFO
        hunted = 0;
        
        % sN is decreased in each iteration, Sardine population=sN=sPop
        sN = sPop;
         
        
        %cc = [2 2];
for it = 2:maxgen
   
    %% This is re-initialization of Sardines
    if sN==0  
           X2 = repmat(lu(1, :), sPop, 1) + unifrnd(0,1,sPop, dim) .* (repmat(lu(2, :) - lu(1, :), sPop, 1));
           fitness2 = feval(fhd,X2',func);         %sardine fitness
           fitness2 = fitness2';
                      
           [bestfitness2, bestindex2] = min(fitness2);
           gbest2 = X2(bestindex2, :);             
           fitnessgbest2 = bestfitness2;   
 
           sN = sPop;
    end %end if   

    % re-initialization of Sardines ends here

        %Initial value of PD ... Eq 8
        PD = 1 - (N / double(N+sN));     
    
        % update Sailfish, first loop in algo
        for i=1:N
            %Lambda based on PD . Eq 7
            lambda = (2 * unifrnd(0, 1) * PD) - PD; 
            ut = umax + (umax-umin) * exp(power(-25*it/maxgen,3));
            
             Smean = mean(X(i, :)); 

            % Update Sailfish position based on Eq. 6
              X(i, :) = ut * gbest -  lambda.* ( unifrnd(0,1).*(Smean - X(i, :)) );

            %Adjust boundaries 
            Flag4ub = X(i, :) > ub';
            Flag4lb = X(i, :) < lb';
            X(i, :) = (X(i, :).*(~(Flag4ub+Flag4lb)))+ub'.*Flag4ub+lb'.*Flag4lb;        
        end
        
        fitness = feval(fhd,X',func);  %sailfish fitness
        fitness = fitness';

         
        % following r1 is proposed in Improved SCA. 
        r1 = b * power((1 - power(it/maxgen,alpha)),beta);              
       
        
    if sN>0
    for j=1:sN        
            AP = unifrnd(0,1);
            r2 = unifrnd(0,pi);
            r3 = unifrnd(0,2);
          if AP < 0.5
                    X2(j, :) = X2(j, :) + (r1*sin(r2).*(r3*gbest - X2(j, :))); 
          else
                    X2(j, :) = X2(j, :) + (r1*cos(r2).*(r3*gbest - X2(j, :))); 
          end
    end     
    end  
     
    for i=1:sN
        % Check if solutions go outside the search space then bring them back
        Flag4ub=X2(i,:)>ub;
        Flag4lb=X2(i,:)<lb;
        X2(i,:)=(X2(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
    end

        %recalculate sardine fitness
         fitness2 = feval(fhd,X2',func);         
         fitness2 = fitness2';
        
        [min_s,min_val] = min(fitness2); %Find Best Sardine
        [min_val2,yy]   = max(fitness); %Find Worst Sailfish
        
        
        % Replace worst sailfish with best sardine if it is better
        if min_s < min_val2
            X(yy,:) = X2(min_val,:);
            X2(min_val,:)=[];
            fitness2(min_val) = [];
            sN = sN-1;
            hunted=1;   %mark replacement is done
        end     
        
        if sN>0
            if hunted == 1 %if hunted then recalculate min sardine
                hunted = 0;
                [min_s,min_val] = min(fitness2); %find best sardine
            end 
            if min_s < fitnessgbest2 %update best sardine if better than previous 
                    fitnessgbest2 = min_s;
                    gbest2 = X2(min_val, :); 
            end

        end 

        [min_val2,yy] = min(fitness); %find best sailfish and update
        if min_val2 < fitnessgbest 
            fitnessgbest = min_val2;
            gbest = X(yy, :);  
        end
     
        run_funcvals = [run_funcvals;ones(N,1)*fitnessgbest];
end
           
            bsf_error_val = abs(fitnessgbest - optimum);
            if bsf_error_val < val_2_reach
                bsf_error_val = 0;
            end
 
            fprintf('alpha %e, %d th run, best-so-far error value = %1.8e\n', alpha, run_id , bsf_error_val)
            outcome = [outcome bsf_error_val];
            
            %% From Noor Code ( print files )
            errorVals= [];
            for w = 1 : progress
                bestold = run_funcvals(RecordFEsFactor(w)) - optimum;
                if abs(bestold)>1e-8
                    errorVals(w)= abs(bestold);
                else
                    bestold=0;
                    errorVals(w)= bestold;
                end
            end
            allerrorvals(:, run_id) = errorVals;
        end %% end 1 run

        
    end
%% end 1 function run

end

end
end 
end
