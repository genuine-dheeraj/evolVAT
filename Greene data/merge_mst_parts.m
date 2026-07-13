function joint_mst_correct_vat_order=merge_mst_parts(vat_mst_parts,K,X,data_point_idx_mapping,nn_idx_mapped,nn_K_dist)

all_mst_part_size=zeros(length(vat_mst_parts),1);

all_potential_inter_cluster_edges=zeros(length(X)*length(vat_mst_parts),4);
all_potential_inter_cluster_edges_idx=1;
for i=1:length(vat_mst_parts)
    this_mst_part_data_points_idx=vat_mst_parts(i).data_points_idx;

    all_mst_part_size(i)=length(this_mst_part_data_points_idx);

    this_mst_part_nn_idx=vat_mst_parts(i).nn_idx;
    this_mst_part_nn_K_dist=vat_mst_parts(i).nn_K_dist;

    tmp=[repelem(this_mst_part_data_points_idx,K,1) reshape(this_mst_part_nn_idx',1,[])' reshape(this_mst_part_nn_K_dist',1,[])'];
    idx=ismember(tmp(:,2),this_mst_part_data_points_idx);
    potential_inter_cluster_edges=tmp(~idx,:);

    [len,~]=size(potential_inter_cluster_edges);
    all_potential_inter_cluster_edges(all_potential_inter_cluster_edges_idx:all_potential_inter_cluster_edges_idx+len-1,:)=[repmat(i,len,1) potential_inter_cluster_edges];
    all_potential_inter_cluster_edges_idx=all_potential_inter_cluster_edges_idx+len;
end
all_potential_inter_cluster_edges(all_potential_inter_cluster_edges_idx:end,:)=[];

[~,idx]=sort(all_potential_inter_cluster_edges(:,end));
all_potential_inter_cluster_edges=all_potential_inter_cluster_edges(idx,:);

[no_of_edges,~]=size(all_potential_inter_cluster_edges);

all_potential_inter_cluster_edges=[all_potential_inter_cluster_edges(:,1:2) zeros(no_of_edges,1) all_potential_inter_cluster_edges(:,3:end)];
for i=1:length(vat_mst_parts)
    idx=ismember(all_potential_inter_cluster_edges(:,4),vat_mst_parts(i).data_points_idx);
    all_potential_inter_cluster_edges(idx,3)=i;
end


mmrs_edges=[];
edges_to_add=[];
this_edge=all_potential_inter_cluster_edges(1,:);
edges_to_add=[edges_to_add;this_edge];
mst_parts_joined=unique(edges_to_add(:,[1 3]));
idx=ismember(all_potential_inter_cluster_edges(:,1),mst_parts_joined) & ismember(all_potential_inter_cluster_edges(:,3),mst_parts_joined);
all_potential_inter_cluster_edges(idx,:)=[];

while(~isempty(all_potential_inter_cluster_edges))

    idx=ismember(all_potential_inter_cluster_edges(:,1),mst_parts_joined) | ismember(all_potential_inter_cluster_edges(:,3),mst_parts_joined);

    all_potential_inter_cluster_edges_this_iter=all_potential_inter_cluster_edges(idx,:);

    if(isempty(all_potential_inter_cluster_edges_this_iter))
        [len,wid]=size(X);
        current_mst_part=zeros(len,1);
        current_mst_points=zeros(len,wid);
        current_mst_points_idx=zeros(len,1);
        current_mst_points_pointer=1;

        not_in_current_mst_part=zeros(len,1);
        not_in_current_mst_points=zeros(len,wid);
        not_in_current_mst_points_idx=zeros(len,1);
        not_in_current_mst_points_pointer=1;

        for i=1:length(vat_mst_parts)
            if(ismember(i,mst_parts_joined))
                tmp=vat_mst_parts(1,i).data_points_idx;
                tmp1=vat_mst_parts(1,i).data_points;
                if(~isempty(tmp))
                    current_mst_part(current_mst_points_pointer:current_mst_points_pointer+length(tmp)-1)=i;
                    current_mst_points_idx(current_mst_points_pointer:current_mst_points_pointer+length(tmp)-1)=tmp;
                    current_mst_points(current_mst_points_pointer:current_mst_points_pointer+length(tmp)-1,:)=tmp1;
                    current_mst_points_pointer=current_mst_points_pointer+length(tmp);
                end
            else
                tmp=vat_mst_parts(1,i).data_points_idx;
                tmp1=vat_mst_parts(1,i).data_points;
                if(~isempty(tmp))
                    not_in_current_mst_part(not_in_current_mst_points_pointer:not_in_current_mst_points_pointer+length(tmp)-1)=i;
                    not_in_current_mst_points_idx(not_in_current_mst_points_pointer:not_in_current_mst_points_pointer+length(tmp)-1)=tmp;
                    not_in_current_mst_points(not_in_current_mst_points_pointer:not_in_current_mst_points_pointer+length(tmp)-1,:)=tmp1;
                    not_in_current_mst_points_pointer=not_in_current_mst_points_pointer+length(tmp);
                end
            end
        end
        current_mst_part(current_mst_points_pointer:end,:)=[];
        current_mst_points(current_mst_points_pointer:end,:)=[];
        current_mst_points_idx(current_mst_points_pointer:end)=[];
        not_in_current_mst_part(not_in_current_mst_points_pointer:end,:)=[];
        not_in_current_mst_points(not_in_current_mst_points_pointer:end,:)=[];
        not_in_current_mst_points_idx(not_in_current_mst_points_pointer:end)=[];

        
        cp=20;
        [m_current_mst_points_idx,~] = samplePlus(current_mst_points,cp);
        [m_not_in_current_mst_points_idx,~] = samplePlus(not_in_current_mst_points,cp);

        [D_jump]=distance2(current_mst_points(m_current_mst_points_idx,:),not_in_current_mst_points(m_not_in_current_mst_points_idx,:));
        [value, index] = min(D_jump(:));
        [row, col] = ind2sub(size(D_jump), index);

        a=current_mst_points_idx(m_current_mst_points_idx(row));

        b=not_in_current_mst_points_idx(m_not_in_current_mst_points_idx(col));
        

        this_edge=[current_mst_part(m_current_mst_points_idx(row)) a not_in_current_mst_part(m_not_in_current_mst_points_idx(col)) b value];
        mmrs_edges=[mmrs_edges;this_edge];
        
    else

        this_edge=all_potential_inter_cluster_edges_this_iter(1,:);
    end

    edges_to_add=[edges_to_add;this_edge];
    mst_parts_joined=unique(edges_to_add(:,[1 3]));
    idx=ismember(all_potential_inter_cluster_edges(:,1),mst_parts_joined) & ismember(all_potential_inter_cluster_edges(:,3),mst_parts_joined);
    all_potential_inter_cluster_edges(idx,:)=[];
end


[no_of_edges_to_add,~]=size(edges_to_add);
if(no_of_edges_to_add)>1
    % sort the edges by mst component size
    edges_to_add_componenets_datapoints=max(all_mst_part_size(edges_to_add(:,[1 3])),[],2);
    [~,idx]=sort(edges_to_add_componenets_datapoints,'descend');
    edges_to_add=edges_to_add(idx,:);
end
fist_edge_first_component_size=all_mst_part_size(edges_to_add(1,1));
fist_edge_second_component_size=all_mst_part_size(edges_to_add(1,3));
if(fist_edge_second_component_size>fist_edge_first_component_size)
    edges_to_add(1,:)=edges_to_add(1,[3 4 1 2 5]);
end

edges_to_add_dup=edges_to_add;

[~,idx]=max(all_mst_part_size);
[~,dim]=size(vat_mst_parts(idx).data_points);
joint_mst_total_no_of_points=sum(all_mst_part_size);
joint_mst_data_points_idx=zeros(joint_mst_total_no_of_points,1);
joint_mst_connecting_point_idx=zeros(joint_mst_total_no_of_points,1);
joint_mst_I=zeros(joint_mst_total_no_of_points,1);
joint_mst_cut=zeros(joint_mst_total_no_of_points,1);
joint_mst_nn_idx=zeros(joint_mst_total_no_of_points,K);
joint_mst_nn_K_dist=zeros(joint_mst_total_no_of_points,K);
joint_mst_iter=1;

this_edge_to_add=edges_to_add(1,:);
edges_to_add(1,:)=[];
first_mst_component=this_edge_to_add(1);
first_mst_component_no_of_points=length(vat_mst_parts(first_mst_component).data_points_idx);
second_mst_component=this_edge_to_add(3);
mst_components_combined=zeros(joint_mst_total_no_of_points,1);
mst_components_combined(1:2)=[first_mst_component second_mst_component];


joint_mst_data_points_idx(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1)=vat_mst_parts(first_mst_component).data_points_idx;
joint_mst_connecting_point_idx(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1)=vat_mst_parts(first_mst_component).C;
joint_mst_I(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1)=vat_mst_parts(first_mst_component).I;
joint_mst_cut(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1)=vat_mst_parts(first_mst_component).cut;
joint_mst_nn_idx(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1,:)=vat_mst_parts(first_mst_component).nn_idx;
joint_mst_nn_K_dist(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1,:)=vat_mst_parts(first_mst_component).nn_K_dist;
joint_mst_iter=joint_mst_iter+first_mst_component_no_of_points;

bridging_edge=this_edge_to_add;
joint_mst_data_points_idx(joint_mst_iter)=bridging_edge(4);
joint_mst_connecting_point_idx(joint_mst_iter)=bridging_edge(2);
joint_mst_I(joint_mst_iter)=joint_mst_iter;
joint_mst_cut(joint_mst_iter)=bridging_edge(5);
joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_idx(vat_mst_parts(second_mst_component).data_points_idx==bridging_edge(4),:);
joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_K_dist(vat_mst_parts(second_mst_component).data_points_idx==bridging_edge(4),:);
joint_mst_iter=joint_mst_iter+1;

second_component_data_points_idx=vat_mst_parts(second_mst_component).data_points_idx;
second_component_edges=[second_component_data_points_idx(2:end) second_component_data_points_idx(vat_mst_parts(second_mst_component).C(2:end)) vat_mst_parts(second_mst_component).cut(2:end)];

added_idx=joint_mst_data_points_idx(joint_mst_iter-1);

while(~isempty(second_component_edges))
    idx1=ismember(second_component_edges(:,1),added_idx);
    idx2=ismember(second_component_edges(:,2),added_idx);
    second_component_edges_to_add=second_component_edges(idx1|idx2,:);
    second_component_edges(idx1|idx2,:)=[];

    second_component_edges_to_add_node_to_add=1*idx1+2*idx2;
    second_component_edges_to_add_node_to_add(second_component_edges_to_add_node_to_add==0)=[];
    [no_of_edges_to_add,~]=size(second_component_edges_to_add);
    for i=1:no_of_edges_to_add
        if(second_component_edges_to_add_node_to_add(i)==1)
            joint_mst_data_points_idx(joint_mst_iter)=second_component_edges_to_add(i,2);
            added_idx=[added_idx second_component_edges_to_add(i,2)];
            joint_mst_connecting_point_idx(joint_mst_iter)=second_component_edges_to_add(i,1);
            joint_mst_I(joint_mst_iter)=joint_mst_iter;
            joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_idx(vat_mst_parts(second_mst_component).data_points_idx==second_component_edges_to_add(i,2),:);
            joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_K_dist(vat_mst_parts(second_mst_component).data_points_idx==second_component_edges_to_add(i,2),:);            
        end
        if(second_component_edges_to_add_node_to_add(i)==2)
            joint_mst_data_points_idx(joint_mst_iter)=second_component_edges_to_add(i,1);
            added_idx=[added_idx second_component_edges_to_add(i,1)];
            joint_mst_connecting_point_idx(joint_mst_iter)=second_component_edges_to_add(i,2);
            joint_mst_I(joint_mst_iter)=joint_mst_iter;
            joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_idx(vat_mst_parts(second_mst_component).data_points_idx==second_component_edges_to_add(i,1),:);
            joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_K_dist(vat_mst_parts(second_mst_component).data_points_idx==second_component_edges_to_add(i,1),:);            
        end
        joint_mst_cut(joint_mst_iter)=second_component_edges_to_add(i,3);
        joint_mst_iter=joint_mst_iter+1;
    end
end

while(~isempty(edges_to_add))

    idx=find(ismember(edges_to_add(:,1),mst_components_combined)|ismember(edges_to_add(:,3),mst_components_combined));

    this_edge_to_add=edges_to_add(idx(1),:);
    edges_to_add(idx(1),:)=[];
    if(sum(this_edge_to_add(1)==mst_components_combined)>0)
        next_mst_component=this_edge_to_add(3);
    else
        next_mst_component=this_edge_to_add(1);
        this_edge_to_add=this_edge_to_add([3 4 1 2 5]); % rearrange the bridging edge so that the component to be added comes at 3rd and 4th position
    end
    mst_components_combined(joint_mst_iter)=next_mst_component;

    bridging_edge=this_edge_to_add;
    joint_mst_data_points_idx(joint_mst_iter)=bridging_edge(4);
    joint_mst_connecting_point_idx(joint_mst_iter)=bridging_edge(2);
    joint_mst_I(joint_mst_iter)=joint_mst_iter;
    joint_mst_cut(joint_mst_iter)=bridging_edge(5);
    joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_idx(vat_mst_parts(next_mst_component).data_points_idx==bridging_edge(4),:);
    joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_K_dist(vat_mst_parts(next_mst_component).data_points_idx==bridging_edge(4),:);
    joint_mst_iter=joint_mst_iter+1;


    next_component_data_points_idx=vat_mst_parts(next_mst_component).data_points_idx;
    next_component_edges=[next_component_data_points_idx(2:end) next_component_data_points_idx(vat_mst_parts(next_mst_component).C(2:end)) vat_mst_parts(next_mst_component).cut(2:end)];

    added_idx=joint_mst_data_points_idx(joint_mst_iter-1);
    while(~isempty(next_component_edges))
        idx1=ismember(next_component_edges(:,1),added_idx);
        idx2=ismember(next_component_edges(:,2),added_idx);
        next_component_edges_to_add=next_component_edges(idx1|idx2,:);
        next_component_edges(idx1|idx2,:)=[];

        next_component_edges_to_add_node_to_add=1*idx1+2*idx2;
        next_component_edges_to_add_node_to_add(next_component_edges_to_add_node_to_add==0)=[];
        [no_of_edges_to_add,~]=size(next_component_edges_to_add);
        for i=1:no_of_edges_to_add
            if(next_component_edges_to_add_node_to_add(i)==1)
                joint_mst_data_points_idx(joint_mst_iter)=next_component_edges_to_add(i,2);
                added_idx=[added_idx next_component_edges_to_add(i,2)];
                joint_mst_connecting_point_idx(joint_mst_iter)=next_component_edges_to_add(i,1);
                joint_mst_I(joint_mst_iter)=joint_mst_iter;
                joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_idx(vat_mst_parts(next_mst_component).data_points_idx==next_component_edges_to_add(i,2),:);
                joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_K_dist(vat_mst_parts(next_mst_component).data_points_idx==next_component_edges_to_add(i,2),:);
            end
            if(next_component_edges_to_add_node_to_add(i)==2)
                joint_mst_data_points_idx(joint_mst_iter)=next_component_edges_to_add(i,1);
                added_idx=[added_idx next_component_edges_to_add(i,1)];
                joint_mst_connecting_point_idx(joint_mst_iter)=next_component_edges_to_add(i,2);
                joint_mst_I(joint_mst_iter)=joint_mst_iter;
                joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_idx(vat_mst_parts(next_mst_component).data_points_idx==next_component_edges_to_add(i,1),:);
                joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_K_dist(vat_mst_parts(next_mst_component).data_points_idx==next_component_edges_to_add(i,1),:);
            end
            joint_mst_cut(joint_mst_iter)=next_component_edges_to_add(i,3);
            joint_mst_iter=joint_mst_iter+1;
        end
    end

end

[Lia,Locb]=ismember(joint_mst_data_points_idx,data_point_idx_mapping(:,2));
joint_mst_data_points=X(Locb,:);

joint_mst_C=joint_mst_connecting_point_idx;
[~,idx]=ismember(joint_mst_connecting_point_idx(first_mst_component_no_of_points+1:end),joint_mst_data_points_idx);
joint_mst_C(first_mst_component_no_of_points+1:end)=idx;

joint_mst = VAT_MST(joint_mst_data_points_idx,joint_mst_data_points,joint_mst_C,joint_mst_I,joint_mst_cut,joint_mst_nn_idx,joint_mst_nn_K_dist);


joint_mst_edges=[joint_mst.I joint_mst.I(joint_mst.C)];
joint_mst_edge_lengths=joint_mst.cut;

joint_mst_edges(1,:)=[];
joint_mst_edge_lengths(1)=[];

[~,idx]=sort(joint_mst_edges(:,2));
joint_mst_edges=joint_mst_edges(idx,:);
joint_mst_edge_lengths=joint_mst_edge_lengths(idx);

[C,ia,~] = unique(joint_mst_edges(:,2));

edge_start_end=zeros(max(max(joint_mst_edges)),3)+NaN;
edge_start_end(:,1)=1:max(max(joint_mst_edges));
edge_start_end(C,2)=ia;
edge_start_end(C(1:end-1),3)=ia(2:end)-1;
edge_start_end(C(end),3)=length(joint_mst_edges);

I_new1=zeros(length(joint_mst.data_points_idx),1);
cut_new1=zeros(length(joint_mst.data_points_idx),1);
I_new1(1)=joint_mst_edges(1,2);
cut_new1(1)=0;
connecting_datapoint=zeros(length(joint_mst.data_points_idx),1);
connecting_datapoint(1)=I_new1(1);

newly_added_node=joint_mst_edges(1,2);
potential_edges=joint_mst_edges(edge_start_end(newly_added_node,2):edge_start_end(newly_added_node,3),:);
potential_edge_lengths=joint_mst_edge_lengths(edge_start_end(newly_added_node,2):edge_start_end(newly_added_node,3));

for i=2:length(joint_mst.data_points_idx)
    [~,idx]=min(potential_edge_lengths);

    already_in_I=potential_edges(idx,2);
    next_in_I=potential_edges(idx,1);

    I_new1(i)=next_in_I;
    connecting_datapoint(i)=already_in_I;
    cut_new1(i)=potential_edge_lengths(idx);

    potential_edges(idx,:)=[];
    potential_edge_lengths(idx)=[];

    if(~isnan(edge_start_end(next_in_I,2)))
        potential_edges=[potential_edges;joint_mst_edges(edge_start_end(next_in_I,2):edge_start_end(next_in_I,3),:)];
        potential_edge_lengths=[potential_edge_lengths;joint_mst_edge_lengths(edge_start_end(next_in_I,2):edge_start_end(next_in_I,3))];
    end
end

[~,C_new2]=ismember(connecting_datapoint,I_new1);

joint_mst_correct_vat_order=joint_mst;
joint_mst_correct_vat_order.I=I_new1;
joint_mst_correct_vat_order.C=C_new2;
joint_mst_correct_vat_order.cut=cut_new1;

