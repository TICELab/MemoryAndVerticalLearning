% Ammar, M.P., Fogarty, L., Kandler, A.
% Analysis of cultural evolution including memory: Memory, innovation and vertical learning
%
% 1.  Fitness difference between population exhibiting vertical learning vs. populations lacking vertical learning
% 2.  Repertoire size and features of sub-optimal variant choice
% 3.  Repertoire compiosition
% 4.  Probability of variant preservation


%% #1
clear all;
clc

%% Fitness differences
setSim= cell(1,2);
setSim{1} = 1:150; %count of files corresponding to a single paranmeter set
setSim{2} = 1:150;


h = [0005 0010 0015 0020 0025 0033 0050 0075 0100 0500 1000]; %range of environmental variability
ef = [0.0005 0.001 0.0015 0.002 0.0025 0.0033 0.005 0.0075 0.01 0.05 0.1];

%include file
name_index = {'File_MainScript_TypeI_Vertical_%04d_set%02d.mat','File_MainScript_TypeI_NoVertical_%04d_set%02d.mat'};
%include path to file, e.g.
% file_name_index = {'XXX/XXX/','XXX/XXX/'};


fit = zeros(2,length(ef));

for nn = 1:length(name_index)

    for k = 1:numel(h)

        index_name = h(k);

        fit_sim = [];

        for s =  1:length(setSim{nn})

            index_set = setSim{nn}(s);
            name = sprintf(name_index{nn},index_name,index_set);
            filename = file_name_index{nn};
            dummy = fullfile(filename,name);
            load(dummy,'FITrecord','Frecord')

            fit_sim = [fit_sim mean(FITrecord(:,end-199:end)')];

        end

        fit_sim = fit_sim(~isnan(fit_sim));
        fit(nn,k) = mean(fit_sim);

    end

end

FullVT=[fit(1,:)];% full vertical
NoVT=[fit(2,:)];% no vertical


pEnv = [0.0005,0.0010,0.0015,0.002,0.0025,0.0033,0.0050,0.0075,0.0100,0.0500,0.1000];
timeBetweenChanges = 1./pEnv;% average number of time steps between changes

fitDiff = FullVT-NoVT;% fitness difference

% plot or scatter difference
scatter(timeBetweenChanges,fitDiff,40,'o','filled','MarkerEdgeColor',[0.49,0.18,0.56],'MarkerFaceColor',[0.49,0.18,0.56])
hold on;
plot(timeBetweenChanges,fitDiff,'Color',[0.49,0.18,0.56],'LineWidth',2)



%% #2
clear all;
clc

%% Repertoire size, frequency and magnitude of sub-optimal variant choice, best versus expressed variant --- for Type I, II, III


setSim= cell(1,6);
setSim{1} = 1:150; %count of files corresponding to a single paranmeter set
setSim{2} = 1:150;
setSim{3} = 1:150;
setSim{4} = 1:150;
setSim{5} = 1:150;
setSim{6} = 1:150;

nSim = length(setSim{1})*20;

h = [1000 0050]; %range of environmental variability
vector = [0.9 1.1 1.9 2.1 2.9 3.1];

%include file
name_index = {'File_MainScript_TypeI_Vertical_%04d_set%02d.mat','File_MainScript_TypeI_NoVertical_%04d_set%02d.mat','File_MainScript_TypeII_Vertical_%04d_set%02d.mat','File_MainScript_TypeII_NoVertical_%04d_set%02d.mat','File_MainScript_TypeIII_Vertical_%04d_set%02d.mat','File_MainScript_TypeIII_NoVertical_%04d_set%02d.mat'};
%include path to file, e.g.
% file_name_index = {'XXX/XXX/','XXX/XXX/','XXX/XXX/','XXX/XXX','XXX/XXX/','XXX/XXX'};

Color_index = [{'0.93 0.69 0.13'},{'0.85 0.33 0.10'},{'0.93 0.69 0.13'},{'0.85 0.33 0.10'},{'0.93 0.69 0.13'},{'0.85 0.33 0.10'}]; 

Env = [1 2];

for nn = 1:length(name_index)

    REP = zeros(1,numel(h));    
    FREQ = zeros(1,numel(h));
    DIST = zeros(1,numel(h));
    EXP = zeros(1,numel(h));
    BEST = zeros(1,numel(h));

    for k = 1:numel(h)

        index_name = h(k);

        wrong_sim = [];
        dist_sim = [];
        Avalue_sim= [];
        Expressed_sim = [];
        Best_sim = [];

        for s =  1:length(setSim{nn})

            index_set = setSim{nn}(s);
            name = sprintf(name_index{nn},index_name,index_set);
            name2 = sprintf(name_index2{nn},index_name,index_set);
            filename = file_name_index{nn};
            load(fullfile(filename,name),'Age','prob_wrong','EnvChanges','Trecord','wrong_dist');
            load(fullfile(filename,name2),'Repertoire_end','ChosenTrait_end');

            wrong_prob = prob_wrong./Age; % rate of wrong choice normalized over individual's age
            wrong_prob(isnan(wrong_prob))=0;
            wrong_sim = [wrong_sim mean(mean(wrong_prob))]; %rates of wrong choices of, averaged over population and simulation

            dist_prob = wrong_dist./Age; % rate of wrong choice normalized over individual's age
            dist_prob(isnan(dist_prob))=0;
            dist_sim = [dist_sim mean(mean(dist_prob))]; %rates of wrong choices of, averaged over population and simulation

            Avalue_sim = [Avalue_sim Trecord(:,end)']; % Average variant count per simualtion            
            
            for si = 1:20

                current = EnvChanges(si,end); %environmental state at the end of the chosen simulation (sim = 1)

                Expressed_sim = [Expressed_sim mean(ChosenTrait_end(:,si,current))];

                Best_Pop = [];

                for i = 1:200
                    
                    Best_Pop = [Best_Pop max(Repertoire_end{i,si,current})];
                    Best_Pop = Best_Pop(Best_Pop~=0); %with no vertical learning exclude zero entries (i.e. offspring with no best variant)
                    
                end

                Best_sim = [Best_sim mean(Best_Pop)];

            end

        end

        REP(1,k) = mean(Avalue_sim);        
        FREQ(1,k) = mean(wrong_sim);
        DIST(1,k) = mean(dist_sim);
        EXP(1,k) = mean(Expressed_sim);
        BEST(1,k) = mean(Best_sim);

    end

    figure(1)
    subplot(4,1,1)
    hold on;
    scatter(vector(nn),REP(:,1),'o','MarkerFaceColor',Color_index{nn},'MarkerEdgeColor',Color_index{nn})
    hold on;
    scatter(vector(nn),REP(:,2),'o','MarkerEdgeColor',Color_index{nn})    
    subplot(4,1,2)
    hold on;
    scatter(vector(nn),FREQ(:,1),'o','MarkerFaceColor',Color_index{nn},'MarkerEdgeColor',Color_index{nn})
    hold on;
    scatter(vector(nn),FREQ(:,2),'o','MarkerEdgeColor',Color_index{nn})        
    subplot(4,1,3)
    hold on;
    scatter(vector(nn),DIST(:,1),'o','MarkerFaceColor',Color_index{nn},'MarkerEdgeColor',Color_index{nn})
    hold on;
    scatter(vector(nn),DIST(:,2),'o','MarkerEdgeColor',Color_index{nn}) 
    subplot(4,1,4)
    hold on;
    scatter(vector(nn),EXP(:,1),'o','MarkerFaceColor',Color_index{nn},'MarkerEdgeColor',Color_index{nn})
    hold on;
    scatter(vector(nn),EXP(:,2),'o','MarkerEdgeColor',Color_index{nn})  
    hold on;
    scatter(vector(nn),BEST(:,1),'pentagram','MarkerFaceColor',Color_index{nn},'MarkerEdgeColor',Color_index{nn})
    hold on;
    scatter(vector(nn),BEST(:,2),'pentagram','MarkerEdgeColor',Color_index{nn})  

end

subplot(4,1,1)
ylabel('Average count of variants')
xlim([0.5 3.5])
xticks([1 2 3])
xticklabels({'Type I','Type II','Type III'})
subplot(4,1,2)
ylabel('Average proportion of sub-optimal choices')
xlim([0.5 3.5])
xticks([1 2 3])
xticklabels({'Type I','Type II','Type III'})
subplot(4,1,3)
ylabel('Average magnitude of sub-optimal choices')
xlim([0.5 3.5])
xticks([1 2 3])
xticklabels({'Type I','Type II','Type III'})
subplot(4,1,4)
ylabel('Expressed versus best variant')
xlim([0.5 3.5])
xticks([1 2 3])
xticklabels({'Type I','Type II','Type III'})



%% #3
clear all;
clc;

%% Repertoire histogram

setSim= cell(1,1);
setSim{1} = 1:150; %count of files corresponding to a single paranmeter set

avec = [0005 0050 0100 1000]; %range of environmental variability
ef = [0.0005 0.005 0.01 0.1];

x1=flip(ef);
x1 = 1./x1;

bins = [0:0.1:0.9];
Env = [1 2];


%include file
name_index = {'File_MainScript_TypeI_Vertical_%04d_set%02d.mat'};
%include path to file, e.g.
% file_name_index = {'XXX/XXX/'};

for nn = 1:length(name_index1)

    for ef = 1:numel(avec)

        index_name = avec(ef);

        ratio = zeros(2,length(0:0.1:0.9),length(setSim{1})*20);

        for s =  1:length(setSim{nn})

            index_set = setSim{nn}(s);

            name = sprintf(name_index{nn},index_name,index_set);
            name1 = sprintf(name_index1{nn},index_name,index_set);
            file_name = file_name_index{nn};
            load(fullfile(file_name,name),'EnvChanges');
            DATA_EX = load(fullfile(file_name,name1));

            a = DATA_EX.Repertoire_end;

            p = EnvChanges;

            for si = 1:20

                current = p(si,end); %environmental state at the end of the chosen simulation (sim = 1)
                notcurrent = setdiff(Env,current);

                env1_traits = [];
                env2_traits = [];

                for i = 1:200
                    b1 = a(i,si,current); %individual i's amax values of traits adapted to the current environmental state
                    b2 = a(i,si,notcurrent); %same for alternative state

                    c1 = b1{1};
                    c2 = b2{1};

                    env1_traits = [env1_traits c1(find(c1>10^-6))]; %all individual's amax values adapted to the current environmental state
                    env2_traits = [env2_traits c2(find(c2>10^-6))]; %same for alternative state

                end

                total_size = zeros(2,length(0:0.1:0.9));

                for j = 1:length(bins)

                    plot_traits1 = env1_traits(find(env1_traits>bins(j) & env1_traits<(bins(j)+0.1)));
                    plot_traits2 = env2_traits(find(env2_traits>bins(j) & env2_traits<(bins(j)+0.1)));

                    size1 = numel(plot_traits1);
                    size2 = numel(plot_traits2);

                    total_size(1,j) = size1;
                    total_size(2,j) = size2;

                end
                
                ratio(:,:,si+(20*(s-1))) = total_size./sum(total_size,2);

            end

        end

        ratio(1,isnan(ratio(1,:,:))) = 0;
        ratio(2,isnan(ratio(2,:,:))) = 0;

        figure(2)
        subplot(2,length(avec),ef)
        bar(mean(ratio(1,:,:),3),'EdgeColor',[0 0 0],'FaceColor',[1 1 1])
        ylim([0 1])
        set(gca,'xtick',[])
        subplot(2,length(avec),ef+length(avec))
        bar(mean(ratio(2,:,:),3),'EdgeColor',[0 0 0],'FaceColor',[1 1 1])
        ylim([0 1])
        set(gca,'xtick',[])

    end

end

han=axes(figure(2),'visible','off');
han.XLabel.Visible = 'on';
xlabel('Benefit level','FontWeight','bold')
han.YLabel.Visible = 'on';
ylabel('Trait count','FontWeight','bold')




%% #4
clear all;
clc

%% Probability of preadapted variant

setSim= cell(1,2);
setSim{1} = 1:150; %count of files corresponding to a single paranmeter set
setSim{2} = 1:150;

nSim = length(setSim{1})*20;


h = [0005 0010 0015 0020 0025 0033 0050 0075 0100 0500 1000]; %range of environmental variability
ef = [0.0005 0.001 0.0015 0.002 0.0025 0.0033 0.005 0.0075 0.01 0.05 0.1];

x1=flip(ef);
x1 = 1./x1;


%include file
name_index = {'File_TypeI_Vertical_%04d_set%02d.mat','File_TypeI_NoVertical_%04d_set%02d.mat'};
%include path to file, e.g.
% file_name_index = {'XXX/XXX/','XXX/XXX/'};

Color_index = [{'0.93,0.69,0.13'},{'0.85,0.33,0.10'}];

Preadaptation_probability = zeros(2,numel(ef));

for nn = 1:length(name_index)

    for k = 1:numel(h)

        index_name = h(k);

        Preadaptation_vector= [];

        for s =  1:length(setSim{nn})

            index_set = setSim{nn}(s);
            name = sprintf(name_index{nn},index_name,index_set);
            filename = file_name_index{nn};
            load(fullfile(filename,name));

            Preadaptation_vector = [Preadaptation_vector Preadaptation];

        end

        Preadaptation_probability(nn,k) = length(find(Preadaptation_vector))/length(Preadaptation_vector);

    end

end

fitnessDiff = Preadaptation_probability(1,:)-Preadaptation_probability(2,:);

figure(1)
plot(x1,flip(Preadaptation_probability(1,:)),'Color',Color_index{1},'LineWidth',2)
hold on;
plot(x1,flip(Preadaptation_probability(2,:)),'Color',Color_index{2},'LineWidth',2)
xlabel('Average time until next change')
ylabel('Probability that at least 1 individual has a trait adapted to the other environment (before a change)')

figure(2)
plot(x1,flip(fitnessDiff),'Color',[0.49,0.18,0.56],'LineWidth',2)
xlabel('Average time until next change')
ylabel('Probability Difference Full vertical transmission - no vertical transmission')
yline(0)



