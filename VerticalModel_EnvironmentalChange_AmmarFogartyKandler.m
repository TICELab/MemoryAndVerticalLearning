% Ammar, M.P., Fogarty, L., Kandler, A.
% Simulation model of cultural evolution including individual and transgenerational memory.
% THIS CODE RUNS OVER BURN-IN PERIOD (i.e. 50 000 time steps) AND BREAKS BEFORE FIRST CHANGE
% 1.  Perception of environment and trait choice
% 2.  Decision on next step: 
%     either
% 2a. Performance of chosen trait
%     or
% 2b. Addition of trait through social learning or individual learning to repertoire and performance of new trait
% 3.  Forgetting
% 4.  Birth - death dynamic: To switch between full vertical learning and no vertical learning, see l.31


   
clear all
clc

rng('shuffle')

N = 200; % number of individuals
T = 500; % maximum number of traits helt by a single individual
nGen = 500*N; % number of time steps
nSim = 20; %number of simulation repeats
pChange = 0.0001; % probability of an environmental change (per time step)
% considered values of pChange: [0.0001 0.0005 0.001 0.0015 0.002 0.0025 0.0033 0.005 0.0075 0.01 0.05 0.1 0.2] 

tau = 0.1; %Softmax parameter
mu_f = 0.05; % probability of mutating propensity of forgetting (per birth event)
mu_s = 0.05; % probability of mutating propensity of social learning (per birth event)
sd = 0.1; % standard deviation of mutation            
verticalError = 0; % 1- fraction of the parent's repertoire that is vertically tranmitted
% considered values of verticalError: [0, 1]
forgettingFilter = 1; % 1: forgetting dynamic is based on number of production events for each trait, 0: forgetting dynamic is random

%Last Generation
Age = zeros(N,nSim);
Preadaptation = NaN(1,nSim);

for s = 1:nSim
    ID = 0;
    % initialising
    Forget = ones(1,N).*0.2;
    Social = ones(1,N).*0.2;

    Fitness = ones(1,N);
    Repertoire = zeros(N,T,7);
    R_initial = randi(2,[1 N]);
    TraitNumbers = zeros(nGen,1);
    
    Env_vec = [1 2]; % environmental states
    Env = 1; % start simulations from state 1

    % initialisation of individual repertoires
    for i = 1:N
        ID = ID+1;
        Repertoire(i,1,R_initial(i)) = rand; % randomly choose the environment, 1 or 2, to which individuals have a well-adapted trait
        Repertoire(i,1,setdiff(Env_vec,R_initial(i))) = 10^-6*rand;% adaptation value of the "other" environment
    end
    
    ChosenTrait = Repertoire(:,1,1:2); 
    Counts = zeros(N,T); % count record of individual's traits
    Counts(:,1) = 1; % initial training of individual's traits is set to 1
    
    flag = 0;

    for t = 1:nGen % loop over time steps        
        
        if flag == 0 & rand<pChange 

            Env = setdiff(Env_vec,Env); %if Burn-In period is not yet over and environment changes, switch to alternative state

            if t > nGen/2

                flag = 1; %if Burn-In period is over and a change happens               

            end
        end

        if flag == 0 %script ends if Burn-In period is over and a change has happened

            Fitness_past = Fitness;
            ChosenTrait_past = ChosenTrait;

            for i = 1:N % loop over all individuals

                %% Recall and trait choice
                AvailableTraits = Repertoire(i,:,Env); % recall adaptive values of all traits previously produced in the current state 
                
                if sum(AvailableTraits)>0 % if cultural repertoire isn't empty, choose a trait

                    choice = randsample(T,1,true,AvailableTraits); % probabilistic choice of a trait from repertoire weighted by adapative value
                    ChosenTrait(i,:) = Repertoire(i,choice,1:2); % adaptive value of chosen trait in both environments
                    LearnProbability = 1-ChosenTrait(i,Env); % adaptive value of chosen trait determines the probabiliy of learning

                else % if cultural repertoire is empty, learn with probability 1

                    LearnProbability = 1;

                end

                 %% Learning
                repFull = numel(find(sum(Repertoire(i,:,:),3)==0)); % find empty spots in individual's repertoires

                if rand>LearnProbability | repFull == 0 % perform the chosen trait

                    Fitness(i) = ChosenTrait(i,Env); % ... perform the chosen trait
                    Counts(i,choice) = Counts(i,choice)+1; % update count record 

                else % otherwise learn a new trait (and add it to the repertoire)

                    if rand<Social(i) % depending on intrinsic propensity, learn socially

                        RoleModel = randsample(N,1,true,Fitness_past); % choose a role model according to observed fitness levels in the last round                  	
                        HaveIt = find(Repertoire(i,:,1)==LearnedTrait(1)); % check whether 'observed; trait is already in individual i's repertoire (based on the adaptive value in the state to which it is adapted)

                        if numel(HaveIt)>=1 % if 'observed'  trait already in repertoire

                            choice = find(Repertoire(i,:,1)==LearnedTrait(1)); % find index of 'observed' trait in individual i's repertoire

                            if numel(choice) > 1 % check whether 'observed' trait exists multiple times (due to random innovation)
                                choice = randsample(numel(choice),1); 
                            end   

                            Fitness(i) = LearnedTrait(Env); % ... and perform this trait 
                            Counts(i,choice) = Counts(i,choice)+1; % update count record

                        else % if 'observed'  trait is not in repertoire 

                            spot = find(sum(Repertoire(i,:,1:2),3)==0,1,'first'); % find empty spots in one's cultural repertoire and choose the first one                                             
                            Repertoire(i,spot,1:2) = LearnedTrait; %add adaptive value of the learnt trait and                               
                            Fitness(i) = LearnedTrait(Env); % perform the trait 
                            Counts(i,spot) = Counts(i,spot)+1; % update count record

                        end

                        ChosenTrait(i,:) = LearnedTrait;

                    else %...innovate a trait

                        % innovation
                        ID = ID + 1; %create unique ID
                        spot = find(sum(Repertoire(i,:,1:2),3)==0,1,'first'); % find empty spots in one's cultural repertoire and choose the first one
                        aMax_1 = rand; 
                        aMax_2 = 10^-6*rand;
                        %%
                        % considered option: type II innovation
                        %%
                        % * r = 10^-5 + (0.8-10^-5).*rand(1,1); %random number uniformly distributed between 10^-5 and 0.9
                        % * aMax_1 = randsample([r rand],1,true,[0.95 0.05]); %in 95% of cases, a variant with adaptation level between 10^-5 and 0.8 is invented, in 5% of cases a random number between 0 and 1 is invented
                        % * aMax_2 = 10^-9 + (10^-8-10^-9).*rand(1,1); %the adaptation value in the other environment is between 10^-8 and 10^-9   
                        %%
                        % considered option: type III innovation
                        %%
                        % * r = 10^-6 + (10^-5-10^-6).*rand(1,1); %random number uniformly distributed between 10^-5 and 10^-6
		                % * aMax_1 = randsample([r rand],1,true,[0.95 0.05]); %in 95% of cases, a variant with adaptation level between 10^-5 and 10^-6 is invented, in 5% of cases a random number between 0 and 1 is invented
                        % * aMax_2 = 10^-9 + (10^-8-10^-9).*rand(1,1); %the adaptation value in the other environment is between 10^-8 and 10^-9       
                        %%
                        % considered option: innovations are correlated
                        %%
                        % * Z = mvnrnd([0 0], correlationMatrix, 1);
		                % * aMax_1 = normcdf(Z(:, 1)); 
                        % * aMax_2 = normcdf(Z(:, 2)); 
                        %%
                        % considered option: innovations with random adapation value in both states
                        %%
                        % * aMax_1 = rand; 
                        % * aMax_2 = rand;
                        Repertoire(i,spot,Env) = aMax_1; % adaptive value in current state 
                        Repertoire(i,spot,setdiff(Env_vec,Env)) = aMax_2; % adaptive value for alternative state
                        Fitness(i) = Repertoire(i,spot,Env); % perform the trait
                        Counts(i,spot) = Counts(i,spot)+1; % update count record
                        ChosenTrait(i,:) = Repertoire(i,spot,1:2);

                    end
                end

                %% Forgetting 
                % Given an intrinsic rate of forgetting, erase a trait from repertoire other than the currently performed based on frequency of trait's usage
                Did = find(Repertoire(i,:,Env)==Fitness(i)); % Remember currently performed trait
                AvailableTraits = find(sum(Repertoire(i,:,1:2),3)~=0); % indices of all traits 

                if rand<Forget(i) && numel(AvailableTraits)>0 % inididual i is prone to forgetting and cultural repertoire is not empty

                    AvailableTraits_h = AvailableTraits; 
                    AvailableTraits_h(AvailableTraits_h==Did)=[];            
                    Counts_h = Counts(i,AvailableTraits_h);

                    if forgettingFilter==1 && numel(AvailableTraits_h) > 1 % forgetting dynamic based on count record --- least used traits are forgotten with higher probability 

                        ForgetThis = randsample(AvailableTraits_h,1,'true',(1-(Counts_h)/sum(Counts_h)));  % choose trait for which we forget one production based on count record

                    elseif forgettingFilter==0 && numel(AvailableTraits_h) > 1  % random forgetting dynamic; or there is only a single trait or none has been trained

                        ForgetThis = randsample(AvailableTraits_h,1); % choose trait for which we forget one production randomly

                    elseif numel(AvailableTraits_h) == 1

                        ForgetThis = AvailableTraits_h;

                    elseif numel(AvailableTraits_h) == 0

                        ForgetThis = [];                    

                    end

                    Counts(i,ForgetThis) = 0; % reset count of trait production 
                    Repertoire(i,ForgetThis,:) = 0; % erase trait from repertoire

                end

            end

            %% Reproduction
            parent = randsample(N,1,true,Fitness); % reproducing individual is chosen based on current performances
            if t == 1
                dead = randi(N,1); % in the very first time step of each simulation the dying individual is chosen at random
            else
                dead = randsample(N,1,true,Age(:,s)); % individual to die is chosen based on age
            end 

            Age(setdiff(1:N,dead),s)=Age(setdiff(1:N,dead),s)+1;
            Age(dead,s) = 0;

            % spot of "dead" individual becomes re-occupied by naive individual inheriting its parent's properties
            Forget(dead) = Forget(parent);
            Social(dead) = Social(parent);

            if rand<mu_f % mutation of propensity to forget

                Forget(dead) = Forget(dead)+sd*randn(1);
                if Forget(dead)>1

                    Forget(dead)=1;

                elseif Forget(dead)<0

                    Forget(dead) = 0;

                end
            end

            if rand<mu_s % mutation of propensity to socially learn

                Social(dead) = Social(dead)+sd*randn(1);
                if Social(dead)>1

                    Social(dead)=1;

                elseif Social(dead)<0

                    Social(dead) = 0;

                end
            end

            % vertical transmission of traits 
            parentTraits = find(sum(Repertoire(parent,:,1:2),3)>0); % find all available traits of parents 
            x = binornd(numel(parentTraits),verticalError); % number of traits to be subtracted from transmission
            offspringTraits = parentTraits(randsample(1:numel(parentTraits),numel(parentTraits)-x)); % randomly choose parentTraits-x traits from parent's repertoire
            offspringTraits = sort(offspringTraits);

            % building the intial repertoire for the naive individual
            Repertoire_dummy = Repertoire;
            Repertoire(dead,:,1:2) = 0;           
            Counts(dead,:) = 0; % reset the count record for naive individual

            for tr = 1:numel(offspringTraits)

                Repertoire(dead,tr,1) = Repertoire_dummy(parent,offspringTraits(tr),1);
                Repertoire(dead,tr,2) = Repertoire_dummy(parent,offspringTraits(tr),2);
                Counts(dead,tr) = 1;

            end                                    
        
        else

            break

        end                      
        
    end            
    
    Preadapted_Indv = sum(Repertoire(:,:,Env)>10^-6,2); %sum of variants adapted to the new environment
    Preadapted_Indv = length(find(Preadapted_Indv)); %count of individuals carrying a preadapted variant
    Preadaptation(1,s) = Preadapted_Indv;

end

%save('File')