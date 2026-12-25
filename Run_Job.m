function Job=Run_Job(Model,Loading_Steps,Analysis_Options,Max_Step_Divisions)

if ~iscell(Loading_Steps) || ~isvector(Loading_Steps) || isempty(Loading_Steps)
    error('Run_Job:InvalidLoadingSteps','Loading_Steps must be a nonempty cell vector.');
end
for i=1:1:length(Loading_Steps)
    Step=Loading_Steps{i};
    if ~isstruct(Step) || ~isscalar(Step) || ~all(isfield(Step,{'Force','U_s'}))
        error('Run_Job:InvalidLoadingStep','Loading step %d must contain Force and U_s.',i);
    end
end

disp('Run Job');
disp('-------------');    
disp(' ');    


Div=zeros(length(Loading_Steps),1);          %Number of divisons applied to each loading step

step=1;

while 1
    
if step>length(Loading_Steps); break; end
    
disp('***********************');    
disp(['Loading step:' num2str(step)]);
disp('***********************');    
disp(' ');

Analysis_Options1=Analysis_Options; 
Analysis_Options1.Force_Tolerance=Analysis_Options.Force_Tolerance; 
Analysis_Options1.Disp_Tolerance=Analysis_Options.Disp_Tolerance;   

if Analysis_Options.Tolerance_Relative==1
Analysis_Options1.Force_Tolerance=Analysis_Options1.Force_Tolerance*2^Div(step);
Analysis_Options1.Disp_Tolerance=Analysis_Options1.Disp_Tolerance*2^Div(step);
end

Model1=Analysis(Model,Loading_Steps{step}.Force,Loading_Steps{step}.U_s,Analysis_Options1); %Analysis

if Model1.Analysis_Status.Convergance==0 && Div(step)<Max_Step_Divisions
    
disp('********Loading step will be divided into two');
disp(' ');

[Loading_Steps, Div]=Divide(Model,Loading_Steps,step,Div);   %Divide Step into two

else

Model=Model1;    
Job{step}.Model=Model;

step=step+1;

end

end

end



function [Loading_Steps, Div]=Divide(Model,Loading_Steps,step,Div)

% Interpolate from the last accepted model, not the rejected trial.
F1=Get_F_ex(Model.Force,Model.NDOF);
F2=Get_F_ex(Loading_Steps{step}.Force,Model.NDOF);
Force_new=Get_Force((F1+F2)/2);

% Empty prescribed displacement retains the current constraint displacement.
U_s=Loading_Steps{step}.U_s;
if isempty(U_s)
    U_s_new=U_s;
else
    U_s_new=(Get_U_s(Model)+U_s)/2;
end

%--------------------------

Div(step)=Div(step)+1;
for i=length(Loading_Steps):-1:step
Loading_Steps{i+1}=Loading_Steps{i};
Div(i+1)=Div(i);
end
Loading_Steps{step}.Force=Force_new;
Loading_Steps{step}.U_s=U_s_new;

end