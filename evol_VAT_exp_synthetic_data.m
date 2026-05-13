clc;
clear all;
close all;

no_of_data_points=1000
no_of_clusters=6
no_of_time_stamps=10

cluster_mean=[4 4;4 -4;-4 4;-4 -4;-7 0;7 0];
cluster_var=[1 1;1 1;1 1;1 1;0.5 0.5;0.5 0.5];

cluster_transition_matrix=[0.95 0.005 0.015 0 0 0.03;0.005 0.95 0 0.015 0 0.03;0.015 0 0.95 0.005 0.03 0;0 0.015 0.005 0.95 0.03 0;0 0 0.05 0.05 0.9 0;0.05 0.05 0 0 0 0.9];
markov_chain = dtmc(cluster_transition_matrix);

cluster_membership_with_time_matrix=zeros(no_of_data_points,no_of_time_stamps);
cluster_membership_with_time_matrix(:,1)=randi(4,no_of_data_points,1);
for i=1:no_of_data_points
    x0=zeros(1,no_of_clusters);
    x0(cluster_membership_with_time_matrix(i,1))=1;
    cluster_membership_with_time_matrix(i,:)=simulate(markov_chain,no_of_time_stamps-1,'X0',x0);
end

no_of_cluster_changes=zeros(no_of_data_points,no_of_time_stamps-1);
for i=2:no_of_time_stamps
    no_of_cluster_changes(:,i-1)=cluster_membership_with_time_matrix(:,i)-cluster_membership_with_time_matrix(:,i-1)~=0;
end
sum(no_of_cluster_changes,1)

no_of_mutating_datapoints_each_time_stamp=no_of_data_points/10;

all_time_dataset=zeros(no_of_data_points*no_of_time_stamps,5); % datapoint_id, time, x, y, label

all_time_dataset(1:no_of_data_points,1)=1:no_of_data_points;
all_time_dataset(1:no_of_data_points,2)=1;
for j=1:no_of_clusters
    idx=cluster_membership_with_time_matrix(:,1)==j;
    this_cluster_no_of_points=sum(idx);
    all_time_dataset(idx,3:4)=[randn(this_cluster_no_of_points,1)*cluster_var(j,1) + cluster_mean(j,1) randn(this_cluster_no_of_points,1)*cluster_var(j,2) + cluster_mean(j,2)];
end
all_time_dataset(1:no_of_data_points,5)=cluster_membership_with_time_matrix(:,1);

all_timestamp_mutating_points=zeros(no_of_mutating_datapoints_each_time_stamp,no_of_time_stamps);
for i=2:no_of_time_stamps
    cluster_jumping_points=find(no_of_cluster_changes(:,i-1));
    remaining_points=setdiff(1:no_of_data_points,cluster_jumping_points);
    a=randperm(length(remaining_points));
    within_cluster_mutating_points=remaining_points(a(1:no_of_mutating_datapoints_each_time_stamp-length(cluster_jumping_points)));

    this_timestamp_mutating_points=unique([cluster_jumping_points;within_cluster_mutating_points']);
    all_timestamp_mutating_points(:,i)=this_timestamp_mutating_points;

    all_time_dataset(no_of_data_points*(i-1)+1:no_of_data_points*i,1)=1:no_of_data_points;
    all_time_dataset(no_of_data_points*(i-1)+1:no_of_data_points*i,2)=i;

    all_time_dataset(no_of_data_points*(i-1)+1:no_of_data_points*i,[3 4])=all_time_dataset(no_of_data_points*(i-2)+1:no_of_data_points*(i-1),[3 4]);
    for j=1:no_of_clusters
        idx=find(cluster_membership_with_time_matrix(this_timestamp_mutating_points,i)==j);
        all_time_dataset(no_of_data_points*(i-1)+this_timestamp_mutating_points(idx),3:4)=[randn(length(idx),1)*cluster_var(j,1) + cluster_mean(j,1) randn(length(idx),1)*cluster_var(j,2) + cluster_mean(j,2)];
    end
    all_time_dataset(no_of_data_points*(i-1)+1:no_of_data_points*i,5)=cluster_membership_with_time_matrix(:,i);
end

data_point_start_timestamp=round(randn(no_of_data_points,1));
data_point_start_timestamp(data_point_start_timestamp<1)=1;

data_point_end_timestamp=round(randn(no_of_data_points,1)+10);
data_point_end_timestamp(data_point_end_timestamp>no_of_time_stamps)=no_of_time_stamps;

all_time_dataset_rows_to_remove=zeros(no_of_data_points*no_of_time_stamps,1);
all_time_dataset_rows_to_remove_idx=1;
for i=1:no_of_data_points
    this_data_point_rows=i:no_of_data_points:no_of_data_points*no_of_time_stamps;
    idx=setdiff(1:no_of_time_stamps,data_point_start_timestamp(i):data_point_end_timestamp(i));
    if(~isempty(idx))
        all_time_dataset_rows_to_remove(all_time_dataset_rows_to_remove_idx:all_time_dataset_rows_to_remove_idx+length(idx)-1)=this_data_point_rows(idx);
        all_time_dataset_rows_to_remove_idx=all_time_dataset_rows_to_remove_idx+length(idx);
    end
end
all_time_dataset_rows_to_remove(all_time_dataset_rows_to_remove_idx:end)=[];

all_time_dataset_with_birth_death=all_time_dataset;

all_time_dataset_with_birth_death(all_time_dataset_rows_to_remove,3:4)=Inf;


all_timestamp_vat_mst=[];
all_step_time=[];

%Parameters
K=50;

% t=1 (first time stamp)
idx=all_time_dataset_with_birth_death(:,2)==1;
X=all_time_dataset_with_birth_death(idx,:);

data_point_idx_mapping=1:length(X);
idx=X(:,3)==Inf;
data_point_idx_mapping(idx)=[];
data_point_idx_mapping=[1:length(data_point_idx_mapping);data_point_idx_mapping]';

X(idx,:)=[];


% Create K-D Tree
Mdl = KDTreeSearcher(X(:,3:4));
[nn_idx,nn_K_dist] = knnsearch(Mdl,X(:,3:4),'K',K);

% Create MST
this_timestamp_vat_mst=create_mst(data_point_idx_mapping(:,1),X(:,3:4),nn_idx,nn_K_dist,K);
this_timestamp_vat_mst.data_points_idx=data_point_idx_mapping(:,2);

[len,wid]=size(this_timestamp_vat_mst.nn_idx);
this_timestamp_vat_mst_nn_idx_mapped=zeros(len,wid);
for i=1:max(data_point_idx_mapping(:,1))
    idx=this_timestamp_vat_mst.nn_idx==data_point_idx_mapping(i,1);
    this_timestamp_vat_mst_nn_idx_mapped(idx)=data_point_idx_mapping(i,2);
end
this_timestamp_vat_mst.nn_idx=this_timestamp_vat_mst_nn_idx_mapped;

this_timestamp_ivat_rdi=iVAT_without_distance_matrix_big_data(this_timestamp_vat_mst.cut);


for time_stamp=2:no_of_time_stamps  

    time_stamp
    
    a=[all_time_dataset_with_birth_death(no_of_data_points*(time_stamp-2)+1:no_of_data_points*(time_stamp-1),:) all_time_dataset_with_birth_death(no_of_data_points*(time_stamp-1)+1:no_of_data_points*time_stamp,:)];
    idx=(a(:,3)==Inf)&(a(:,8)~=Inf);
    
    added_datapoint_idx=a(idx,6);
    added_datapoints=a(idx,6:end);

    a(idx,:)=[];
    idx=(a(:,3)~=Inf)&(a(:,8)==Inf);
    deleted_datapoint_idx=a(idx,1);
    deleted_datapoints=a(idx,1:5);

    a(idx,:)=[];
    idx=(a(:,3)~=a(:,8))|(a(:,4)~=a(:,9));
    mutating_datapoint_idx=a(idx,1);
    mutating_datapoint_old=a(idx,1:5);
    mutating_datapoint_new=a(idx,6:end);

    idx=all_time_dataset_with_birth_death(:,2)==time_stamp;
    X=all_time_dataset_with_birth_death(idx,:);

    data_point_idx_mapping=1:length(X);
    idx=X(:,3)==Inf;
    data_point_idx_mapping(idx)=[];
    data_point_idx_mapping=[1:length(data_point_idx_mapping);data_point_idx_mapping]';

    X(idx,:)=[];

    vat_mst_parts = this_timestamp_vat_mst.split_vat_mst_efficient(vertcat(mutating_datapoint_idx, deleted_datapoint_idx),Mdl);
    
    Mdl = KDTreeSearcher(X(:,3:4));
    [nn_idx,nn_K_dist] = knnsearch(Mdl,X(:,3:4),'K',K);

    [len,wid]=size(nn_idx);
    nn_idx_mapped=zeros(len,wid);
    for i=1:max(data_point_idx_mapping(:,1))
        idx=nn_idx==data_point_idx_mapping(i,1);
        nn_idx_mapped(idx)=data_point_idx_mapping(i,2);
    end


    for i=1:length(vat_mst_parts)
        for j=1:length(vat_mst_parts(i).data_points_idx)
            idx=data_point_idx_mapping(:,2)==vat_mst_parts(i).data_points_idx(j);
            vat_mst_parts(i).data_points(j,:)=X(idx,3:4);
            vat_mst_parts(i).nn_idx(j,:)=nn_idx_mapped(idx,:);
            vat_mst_parts(i).nn_K_dist(j,:)=nn_K_dist(idx,:);
        end
    end


    mutating_datapoint_idx_mapped=zeros(length(mutating_datapoint_idx),1);
    for i=1:length(mutating_datapoint_idx)
        idx=data_point_idx_mapping(:,2)==mutating_datapoint_idx(i);
        mutating_datapoint_idx_mapped(i)=data_point_idx_mapping(idx,1);
    end
    mutating_datapoint_new_dist_sorted_idx=nn_idx_mapped(mutating_datapoint_idx_mapped,:);
    mutating_datapoint_new_dist_sorted_idx=mutating_datapoint_new_dist_sorted_idx';
    mutating_datapoint_new_dist_sorted=nn_K_dist(mutating_datapoint_idx_mapped,:);
    mutating_datapoint_new_dist_sorted=mutating_datapoint_new_dist_sorted';

    added_datapoint_idx_mapped=zeros(length(added_datapoint_idx),1);
    for i=1:length(added_datapoint_idx)
        idx=data_point_idx_mapping(:,2)==added_datapoint_idx(i);
        added_datapoint_idx_mapped(i)=data_point_idx_mapping(idx,1);
    end
    added_datapoint_new_dist_sorted_idx=nn_idx_mapped(added_datapoint_idx_mapped,:);
    added_datapoint_new_dist_sorted_idx=added_datapoint_new_dist_sorted_idx';
    added_datapoint_new_dist_sorted=nn_K_dist(added_datapoint_idx_mapped,:);
    added_datapoint_new_dist_sorted=added_datapoint_new_dist_sorted';

    
    for i=1:length(mutating_datapoint_idx)
        vat_mst_parts(length(vat_mst_parts)+1) = VAT_MST(mutating_datapoint_idx(i),mutating_datapoint_new(i,3:4),1,1,0,mutating_datapoint_new_dist_sorted_idx(:,i)',mutating_datapoint_new_dist_sorted(:,i)');
    end

    for i=1:length(added_datapoint_idx)
        vat_mst_parts(length(vat_mst_parts)+1) = VAT_MST(added_datapoint_idx(i),added_datapoints(i,3:4),1,1,0,added_datapoint_new_dist_sorted_idx(:,i)',added_datapoint_new_dist_sorted(:,i)');
    end

    joint_mst=merge_mst_parts(vat_mst_parts,K,X(:,3:4),data_point_idx_mapping,nn_idx_mapped,nn_K_dist);
    
    
    this_timestamp_ivat_rdi=iVAT_without_distance_matrix_big_data(joint_mst.cut);

    this_timestamp_vat_mst=joint_mst;
       

end

