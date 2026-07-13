function joint_mst_correct_vat_order=merge_mst_parts(vat_mst_parts,K,X,data_point_idx_mapping,nn_idx_mapped,nn_K_dist)

all_mst_part_size=zeros(length(vat_mst_parts),1);

all_potential_inter_cluster_edges=zeros(length(X)*length(vat_mst_parts),4);
all_potential_inter_cluster_edges_idx=1;
for i=1:length(vat_mst_parts)
    this_mst_part_data_points_idx=vat_mst_parts(i).data_points_idx;

    all_mst_part_size(i)=length(this_mst_part_data_points_idx);

    this_mst_part_nn_idx=vat_mst_parts(i).nn_idx;
    this_mst_part_nn_K_dist=vat_mst_parts(i).nn_K_dist;

    % a=repelem(this_mst_part_data_points_idx,K,1);
    % b=reshape(this_mst_part_nn_idx',1,[])'; 
    % c=reshape(this_mst_part_nn_K_dist',1,[])';

    tmp=[repelem(this_mst_part_data_points_idx,K,1) reshape(this_mst_part_nn_idx',1,[])' reshape(this_mst_part_nn_K_dist',1,[])'];
    idx=ismember(tmp(:,2),this_mst_part_data_points_idx);
    potential_inter_cluster_edges=tmp(~idx,:);

    [len,~]=size(potential_inter_cluster_edges);
    all_potential_inter_cluster_edges(all_potential_inter_cluster_edges_idx:all_potential_inter_cluster_edges_idx+len-1,:)=[repmat(i,len,1) potential_inter_cluster_edges];
    all_potential_inter_cluster_edges_idx=all_potential_inter_cluster_edges_idx+len;
    %all_potential_inter_cluster_edges=[all_potential_inter_cluster_edges;[repmat(i,len,1) potential_inter_cluster_edges]];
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

%all_potential_inter_cluster_edges1=all_potential_inter_cluster_edges;

mmrs_edges=[];
edges_to_add=[];
this_edge=all_potential_inter_cluster_edges(1,:);
edges_to_add=[edges_to_add;this_edge];
mst_parts_joined=unique(edges_to_add(:,[1 3]));
idx=ismember(all_potential_inter_cluster_edges(:,1),mst_parts_joined) & ismember(all_potential_inter_cluster_edges(:,3),mst_parts_joined);
%idx=((all_potential_inter_cluster_edges(:,1)==edges_to_add(end,1))&(all_potential_inter_cluster_edges(:,3)==edges_to_add(end,3)))|(all_potential_inter_cluster_edges(:,1)==edges_to_add(end,3))&(all_potential_inter_cluster_edges(:,3)==edges_to_add(end,1));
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
                if(length(tmp1)==2)
                    1
                end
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
        % idx_a=data_point_idx_mapping(:,2)==a;
        % a_mapped=data_point_idx_mapping(idx_a,1);

        b=not_in_current_mst_points_idx(m_not_in_current_mst_points_idx(col));
        % idx_b=data_point_idx_mapping(:,2)==b;
        % b_mapped=data_point_idx_mapping(idx_b,1);
        

        this_edge=[current_mst_part(m_current_mst_points_idx(row)) a not_in_current_mst_part(m_not_in_current_mst_points_idx(col)) b value];
        mmrs_edges=[mmrs_edges;this_edge];

        % figure;
        % hold all;
        % for i=1:length(mst_parts_joined)
        %     scatter(vat_mst_parts(mst_parts_joined(i)).data_points(:,1),vat_mst_parts(mst_parts_joined(i)).data_points(:,2));
        % end
        % scatter(current_mst_points(m_current_mst_points_idx,1),current_mst_points(m_current_mst_points_idx,2),'r','filled');
        % scatter(not_in_current_mst_points(m_not_in_current_mst_points_idx,1),not_in_current_mst_points(m_not_in_current_mst_points_idx,2),'b','filled');
        % plot([X(this_edge(2),1) X(this_edge(4),1)],[X(this_edge(2),2) X(this_edge(4),2)])
    else

        this_edge=all_potential_inter_cluster_edges_this_iter(1,:);
    end

    edges_to_add=[edges_to_add;this_edge];
    mst_parts_joined=unique(edges_to_add(:,[1 3]));
    idx=ismember(all_potential_inter_cluster_edges(:,1),mst_parts_joined) & ismember(all_potential_inter_cluster_edges(:,3),mst_parts_joined);
    %idx=((all_potential_inter_cluster_edges(:,1)==edges_to_add(end,1))&(all_potential_inter_cluster_edges(:,3)==edges_to_add(end,3)))|(all_potential_inter_cluster_edges(:,1)==edges_to_add(end,3))&(all_potential_inter_cluster_edges(:,3)==edges_to_add(end,1));
    all_potential_inter_cluster_edges(idx,:)=[];
end

% if(~isempty(mmrs_edges))
%     % Visualize MST parts, and old and new representation of the mutating point
%     node_colors = distinguishable_colors(length(vat_mst_parts)+2);
% 
%     figure;
%     hold all;
%     for i=1:length(vat_mst_parts)
%         vat_mst_parts(i).visualize_vat_mst(node_colors(i,:));
%     end
%     axis equal;
%     [len,~]=size(edges_to_add);
%     for i=1:len
%         tmp=edges_to_add(i,2);
%         tmp1=edges_to_add(i,4);
%         tmp_idx=data_point_idx_mapping(:,2)==tmp;
%         tmp1_idx=data_point_idx_mapping(:,2)==tmp1;
% 
%         plot([X(tmp_idx,1) X(tmp1_idx,1)],[X(tmp_idx,2) X(tmp1_idx,2)],'r','LineWidth',6);
%     end
%     [len,~]=size(mmrs_edges);
%     for i=1:len
%         tmp=mmrs_edges(i,2);
%         tmp1=mmrs_edges(i,4);
%         tmp_idx=data_point_idx_mapping(:,2)==tmp;
%         tmp1_idx=data_point_idx_mapping(:,2)==tmp1;
% 
%         plot([X(tmp_idx,1) X(tmp1_idx,1)],[X(tmp_idx,2) X(tmp1_idx,2)],'b','LineWidth',6);
%     end
%     1
% end


% edges_to_add1=[];
% mst_parts_joined=zeros(length(vat_mst_parts));
% mst_parts_joined_idx=1;
% while(~isempty(all_potential_inter_cluster_edges1))
%     this_edge=all_potential_inter_cluster_edges1(1,:);
%     edges_to_add1=[edges_to_add1;this_edge];
% 
%         this_edge_mst_parts=this_edge([1 3]);
%         tmp=ismember(mst_parts_joined,this_edge_mst_parts);
%         if(sum(sum(tmp))==0)
%             mst_parts_joined(mst_parts_joined_idx,1:length(this_edge_mst_parts))=this_edge_mst_parts;
%             mst_parts_joined_idx=mst_parts_joined_idx+1;
% 
%             idx=ismember(all_potential_inter_cluster_edges1(:,1),this_edge_mst_parts) & ismember(all_potential_inter_cluster_edges1(:,3),this_edge_mst_parts);
%             %idx=((all_potential_inter_cluster_edges(:,1)==edges_to_add(end,1))&(all_potential_inter_cluster_edges(:,3)==edges_to_add(end,3)))|(all_potential_inter_cluster_edges(:,1)==edges_to_add(end,3))&(all_potential_inter_cluster_edges(:,3)==edges_to_add(end,1));
%             all_potential_inter_cluster_edges1(idx,:)=[];
%         else
%             idx1=find(sum(tmp,2));
% 
%             tmp1=mst_parts_joined(idx1,:);
%             tmp1(tmp1==0)=[];
%             tmp1=unique([tmp1 this_edge_mst_parts]);
%             if(isscalar(idx1))
%                 mst_parts_joined(idx1,1:length(tmp1))=tmp1;
%             else
%                 mst_parts_joined(idx1(1),1:length(tmp1))=tmp1;
%                 mst_parts_joined(idx1(2),:)=[];
%                 mst_parts_joined_idx=mst_parts_joined_idx-1;
%             end
%             idx=ismember(all_potential_inter_cluster_edges1(:,1),tmp1) & ismember(all_potential_inter_cluster_edges1(:,3),tmp1);
%             %idx=((all_potential_inter_cluster_edges(:,1)==edges_to_add(end,1))&(all_potential_inter_cluster_edges(:,3)==edges_to_add(end,3)))|(all_potential_inter_cluster_edges(:,1)==edges_to_add(end,3))&(all_potential_inter_cluster_edges(:,3)==edges_to_add(end,1));
%             all_potential_inter_cluster_edges1(idx,:)=[];
%         end
% 
% 
% 
% end
% toc
% %edges_to_add=edges_to_add1;
% 
% if(sum(edges_to_add(:,5))-sum(edges_to_add1(:,5))>10e-10)
%     1
% end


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
%joint_mst_data_points=zeros(joint_mst_total_no_of_points,dim);
%joint_mst_C=zeros(joint_mst_total_no_of_points,1);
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
%second_mst_component_no_of_points=length(vat_mst_parts(second_mst_component).data_points_idx);
mst_components_combined=zeros(joint_mst_total_no_of_points,1);
mst_components_combined(1:2)=[first_mst_component second_mst_component];


joint_mst_data_points_idx(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1)=vat_mst_parts(first_mst_component).data_points_idx;
%joint_mst_data_points(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1,:)=vat_mst_parts(first_mst_component).data_points;
%joint_mst_C(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1)=vat_mst_parts(first_mst_component).C;
joint_mst_connecting_point_idx(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1)=vat_mst_parts(first_mst_component).C;
joint_mst_I(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1)=vat_mst_parts(first_mst_component).I;
joint_mst_cut(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1)=vat_mst_parts(first_mst_component).cut;
joint_mst_nn_idx(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1,:)=vat_mst_parts(first_mst_component).nn_idx;
joint_mst_nn_K_dist(joint_mst_iter:joint_mst_iter+first_mst_component_no_of_points-1,:)=vat_mst_parts(first_mst_component).nn_K_dist;
joint_mst_iter=joint_mst_iter+first_mst_component_no_of_points;

bridging_edge=this_edge_to_add;
joint_mst_data_points_idx(joint_mst_iter)=bridging_edge(4);
%joint_mst_data_points(joint_mst_iter,:)=vat_mst_parts(second_mst_component).data_points(vat_mst_parts(second_mst_component).data_points_idx==bridging_edge(4),:);
%joint_mst_C(joint_mst_iter)=find(joint_mst_data_points_idx==bridging_edge(2));
joint_mst_connecting_point_idx(joint_mst_iter)=bridging_edge(2);
joint_mst_I(joint_mst_iter)=joint_mst_iter;
joint_mst_cut(joint_mst_iter)=bridging_edge(5);
joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_idx(vat_mst_parts(second_mst_component).data_points_idx==bridging_edge(4),:);
joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_K_dist(vat_mst_parts(second_mst_component).data_points_idx==bridging_edge(4),:);
joint_mst_iter=joint_mst_iter+1;

second_component_data_points_idx=vat_mst_parts(second_mst_component).data_points_idx;
%second_component_data_points=vat_mst_parts(second_mst_component).data_points;
second_component_edges=[second_component_data_points_idx(2:end) second_component_data_points_idx(vat_mst_parts(second_mst_component).C(2:end)) vat_mst_parts(second_mst_component).cut(2:end)];

added_idx=joint_mst_data_points_idx(joint_mst_iter-1);
%remaining_idx=second_component_data_points_idx;
%remaining_idx(remaining_idx==added_idx)=[];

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
            %remaining_idx(remaining_idx==second_component_edges_to_add(i,2))=[];
            %joint_mst_data_points(joint_mst_iter,:)=second_component_data_points(second_component_data_points_idx==second_component_edges_to_add(i,2),:);
            %joint_mst_C(joint_mst_iter)=find(joint_mst_data_points_idx==second_component_edges_to_add(i,1));
            joint_mst_connecting_point_idx(joint_mst_iter)=second_component_edges_to_add(i,1);
            joint_mst_I(joint_mst_iter)=joint_mst_iter;
            joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_idx(vat_mst_parts(second_mst_component).data_points_idx==second_component_edges_to_add(i,2),:);
            joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(second_mst_component).nn_K_dist(vat_mst_parts(second_mst_component).data_points_idx==second_component_edges_to_add(i,2),:);            
        end
        if(second_component_edges_to_add_node_to_add(i)==2)
            joint_mst_data_points_idx(joint_mst_iter)=second_component_edges_to_add(i,1);
            added_idx=[added_idx second_component_edges_to_add(i,1)];
            %remaining_idx(remaining_idx==second_component_edges_to_add(i,1))=[];
            %joint_mst_data_points(joint_mst_iter,:)=second_component_data_points(second_component_data_points_idx==second_component_edges_to_add(i,1),:);
            %joint_mst_C(joint_mst_iter)=find(joint_mst_data_points_idx==second_component_edges_to_add(i,2));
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
    %joint_mst_data_points(joint_mst_iter,:)=vat_mst_parts(next_mst_component).data_points(vat_mst_parts(next_mst_component).data_points_idx==bridging_edge(4),:);
    %joint_mst_C(joint_mst_iter)=find(joint_mst_data_points_idx==bridging_edge(2));
    joint_mst_connecting_point_idx(joint_mst_iter)=bridging_edge(2);
    joint_mst_I(joint_mst_iter)=joint_mst_iter;
    joint_mst_cut(joint_mst_iter)=bridging_edge(5);
    % if(isempty(vat_mst_parts(next_mst_component).nn_idx(vat_mst_parts(next_mst_component).data_points_idx==bridging_edge(4),:)))
    %     idx=data_point_idx_mapping(:,2)==bridging_edge(4);
    %     joint_mst_nn_idx(joint_mst_iter,:)=nn_idx_mapped(idx,:);
    %     joint_mst_nn_K_dist(joint_mst_iter,:)=nn_K_dist(idx,:);
    % else
    %     joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_idx(vat_mst_parts(next_mst_component).data_points_idx==bridging_edge(4),:);
    %     joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_K_dist(vat_mst_parts(next_mst_component).data_points_idx==bridging_edge(4),:);
    % end
    joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_idx(vat_mst_parts(next_mst_component).data_points_idx==bridging_edge(4),:);
    joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_K_dist(vat_mst_parts(next_mst_component).data_points_idx==bridging_edge(4),:);
    joint_mst_iter=joint_mst_iter+1;


    next_component_data_points_idx=vat_mst_parts(next_mst_component).data_points_idx;
    %next_component_data_points=vat_mst_parts(next_mst_component).data_points;
    next_component_edges=[next_component_data_points_idx(2:end) next_component_data_points_idx(vat_mst_parts(next_mst_component).C(2:end)) vat_mst_parts(next_mst_component).cut(2:end)];

    added_idx=joint_mst_data_points_idx(joint_mst_iter-1);
    %remaining_idx=next_component_data_points_idx;
    %remaining_idx(remaining_idx==added_idx)=[];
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
                %remaining_idx(remaining_idx==next_component_edges_to_add(i,2))=[];
                %joint_mst_data_points(joint_mst_iter,:)=next_component_data_points(next_component_data_points_idx==next_component_edges_to_add(i,2),:);
                %joint_mst_C(joint_mst_iter)=find(joint_mst_data_points_idx==next_component_edges_to_add(i,1));
                joint_mst_connecting_point_idx(joint_mst_iter)=next_component_edges_to_add(i,1);
                joint_mst_I(joint_mst_iter)=joint_mst_iter;
                joint_mst_nn_idx(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_idx(vat_mst_parts(next_mst_component).data_points_idx==next_component_edges_to_add(i,2),:);
                joint_mst_nn_K_dist(joint_mst_iter,:)=vat_mst_parts(next_mst_component).nn_K_dist(vat_mst_parts(next_mst_component).data_points_idx==next_component_edges_to_add(i,2),:);
            end
            if(next_component_edges_to_add_node_to_add(i)==2)
                joint_mst_data_points_idx(joint_mst_iter)=next_component_edges_to_add(i,1);
                added_idx=[added_idx next_component_edges_to_add(i,1)];
                %remaining_idx(remaining_idx==next_component_edges_to_add(i,1))=[];
                %joint_mst_data_points(joint_mst_iter,:)=next_component_data_points(next_component_data_points_idx==next_component_edges_to_add(i,1),:);
                % joint_mst_C(joint_mst_iter)=find(joint_mst_data_points_idx==next_component_edges_to_add(i,2));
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

% joint_mst_data_points_1=X(joint_mst_data_points_idx,:);
% if(sum(sum(abs(joint_mst_data_points-joint_mst_data_points_1)))>0)
%     1
% end
% 
% joint_mst_C_1=joint_mst_connecting_point_idx;
% [~,idx]=ismember(joint_mst_connecting_point_idx(first_mst_component_no_of_points+1:end),joint_mst_data_points_idx);
% joint_mst_C_1(first_mst_component_no_of_points+1:end)=idx;
% if(sum(abs(joint_mst_C-joint_mst_C_1))>0)
%     2
% end

[Lia,Locb]=ismember(joint_mst_data_points_idx,data_point_idx_mapping(:,2));
joint_mst_data_points=X(Locb,:);

joint_mst_C=joint_mst_connecting_point_idx;
[~,idx]=ismember(joint_mst_connecting_point_idx(first_mst_component_no_of_points+1:end),joint_mst_data_points_idx);
joint_mst_C(first_mst_component_no_of_points+1:end)=idx;

joint_mst = VAT_MST(joint_mst_data_points_idx,joint_mst_data_points,joint_mst_C,joint_mst_I,joint_mst_cut,joint_mst_nn_idx,joint_mst_nn_K_dist);
%joint_mst_I=joint_mst.data_points_idx(joint_mst.I)'


% joint_mst_edges=[joint_mst.I joint_mst.I(joint_mst.C)];
% joint_mst_edge_lengths=joint_mst.cut;
% 
% joint_mst_edges(1,:)=[];
% joint_mst_edge_lengths(1)=[];
% 
% %tic
% %vat_reordering_idx=zeros(length(joint_mst.data_points_idx));
% %vat_reordering_idx(1)=1;
% I_new=zeros(length(joint_mst.data_points_idx),1);
% C_new=zeros(length(joint_mst.data_points_idx),1);
% cut_new=zeros(length(joint_mst.data_points_idx),1);
% I_new(1)=joint_mst.I(1);
% C_new(1)=joint_mst.C(1);
% cut_new(1)=joint_mst.cut(1);
% 
% for i=2:length(joint_mst.data_points_idx)
%     potential_edges_idx=ismember(joint_mst_edges,I_new(1:i-1));
%     potential_edges_idx_1=sum(potential_edges_idx,2)>0;
% 
%     potential_edges=joint_mst_edges(potential_edges_idx_1,:);
%     potential_edges_connecting_idx=potential_edges_idx(potential_edges_idx_1,:);
%     potential_edge_lengths=joint_mst_edge_lengths(potential_edges_idx_1);
% 
%     [~,idx]=min(potential_edge_lengths);
% 
%     already_in_I=potential_edges(idx,potential_edges_connecting_idx(idx,:));
%     next_in_I=potential_edges(idx,~potential_edges_connecting_idx(idx,:));
% 
% 
%     I_new(i)=next_in_I;
%     C_new(i)=find(I_new==already_in_I);
%     cut_new(i)=potential_edge_lengths(idx);
% 
%     tmp=find(potential_edges_idx_1);
%     joint_mst_edges(tmp(idx),:)=[];
%     joint_mst_edge_lengths(tmp(idx))=[];
% end
% %toc
% 
% % joint_mst_correct_vat_order=joint_mst;
% % joint_mst_correct_vat_order.I=I_new;
% % joint_mst_correct_vat_order.C=C_new;
% % joint_mst_correct_vat_order.cut=cut_new;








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

%tic

I_new1=zeros(length(joint_mst.data_points_idx),1);
%C_new1=zeros(length(joint_mst.data_points_idx),1);
cut_new1=zeros(length(joint_mst.data_points_idx),1);
I_new1(1)=joint_mst_edges(1,2);
%C_new1(1)=1;
cut_new1(1)=0;
connecting_datapoint=zeros(length(joint_mst.data_points_idx),1);
connecting_datapoint(1)=I_new1(1);

newly_added_node=joint_mst_edges(1,2);
potential_edges=joint_mst_edges(edge_start_end(newly_added_node,2):edge_start_end(newly_added_node,3),:);
potential_edge_lengths=joint_mst_edge_lengths(edge_start_end(newly_added_node,2):edge_start_end(newly_added_node,3));

for i=2:length(joint_mst.data_points_idx)
    [~,idx]=min(potential_edge_lengths);

    % if(sum(potential_edges(idx,1)==I_new1(1:i-1))==0)
    %     already_in_I=potential_edges(idx,2);
    %     next_in_I=potential_edges(idx,1);
    %     1
    % else
    %     already_in_I=potential_edges(idx,1);
    %     next_in_I=potential_edges(idx,2);
    %     2
    % end

    already_in_I=potential_edges(idx,2);
    next_in_I=potential_edges(idx,1);

    I_new1(i)=next_in_I;
    %C_new1(i)=find(I_new1==already_in_I);
    connecting_datapoint(i)=already_in_I;
    cut_new1(i)=potential_edge_lengths(idx);

    potential_edges(idx,:)=[];
    potential_edge_lengths(idx)=[];

    if(~isnan(edge_start_end(next_in_I,2)))
        potential_edges=[potential_edges;joint_mst_edges(edge_start_end(next_in_I,2):edge_start_end(next_in_I,3),:)];
        potential_edge_lengths=[potential_edge_lengths;joint_mst_edge_lengths(edge_start_end(next_in_I,2):edge_start_end(next_in_I,3))];
    end
end
%toc

[~,C_new2]=ismember(connecting_datapoint,I_new1);
%sum(abs(C_new1-C_new2))

% sum(abs(I_new-I_new1))
% sum(abs(C_new-C_new1))
% sum(abs(cut_new-cut_new1))

% joint_mst_correct_vat_order=1;
joint_mst_correct_vat_order=joint_mst;
joint_mst_correct_vat_order.I=I_new1;
joint_mst_correct_vat_order.C=C_new2;
joint_mst_correct_vat_order.cut=cut_new1;

%sum(joint_mst.I-I_new1)






% joint_mst_no_of_datapoints=sum(all_mst_part_size);
% joint_mst_edges1=zeros(joint_mst_no_of_datapoints-1,2);
% joint_mst_edge_lengths1=zeros(joint_mst_no_of_datapoints-1,1);
% joint_mst_edges1_iter=1;
% for i=1:length(vat_mst_parts)
%     if(~isempty(vat_mst_parts(i).data_points_idx))
%         this_partition_data_point_idx=vat_mst_parts(i).data_points_idx;
%         this_partition_I=vat_mst_parts(i).I;
%         this_partition_C=vat_mst_parts(i).C;
%         this_partition_cut=vat_mst_parts(i).cut;
% 
%         this_partition_edges=[this_partition_data_point_idx(this_partition_I) this_partition_data_point_idx(this_partition_I(this_partition_C))];
%         this_partition_edge_lengths=this_partition_cut;
% 
%         joint_mst_edges1(joint_mst_edges1_iter:joint_mst_edges1_iter+length(this_partition_edge_lengths)-2,:)=this_partition_edges(2:end,:);
%         joint_mst_edge_lengths1(joint_mst_edges1_iter:joint_mst_edges1_iter+length(this_partition_edge_lengths)-2)=this_partition_edge_lengths(2:end);
%         joint_mst_edges1_iter=joint_mst_edges1_iter+length(this_partition_edge_lengths)-1;
%     end
% 
% end
% 
% [len,~]=size(edges_to_add_dup);
% joint_mst_edges1(joint_mst_edges1_iter:joint_mst_edges1_iter+len-1,:)=edges_to_add_dup(:,[2 4]);
% joint_mst_edge_lengths1(joint_mst_edges1_iter:joint_mst_edges1_iter+len-1)=edges_to_add_dup(:,5);
% 
% [~,idx]=sort(joint_mst_edges1(:,2));
% joint_mst_edges1=joint_mst_edges1(idx,:);
% joint_mst_edge_lengths1=joint_mst_edge_lengths1(idx);
% 
% [C,ia,~] = unique(joint_mst_edges1(:,2));
% 
% edge_start_end=zeros(max(max(joint_mst_edges1)),3)+NaN;
% edge_start_end(:,1)=1:max(max(joint_mst_edges1));
% edge_start_end(C,2)=ia;
% edge_start_end(C(1:end-1),3)=ia(2:end)-1;
% edge_start_end(C(end),3)=length(joint_mst_edges1);
% 
% %tic
% 
% I_new1=zeros(joint_mst_no_of_datapoints,1);
% %C_new1=zeros(length(joint_mst.data_points_idx),1);
% cut_new1=zeros(joint_mst_no_of_datapoints,1);
% I_new1(1)=joint_mst_edges1(1,2);
% %C_new1(1)=1;
% cut_new1(1)=0;
% connecting_datapoint=zeros(joint_mst_no_of_datapoints,1);
% connecting_datapoint(1)=I_new1(1);
% 
% newly_added_node=joint_mst_edges1(1,2);
% potential_edges=joint_mst_edges1(edge_start_end(newly_added_node,2):edge_start_end(newly_added_node,3),:);
% potential_edge_lengths=joint_mst_edge_lengths1(edge_start_end(newly_added_node,2):edge_start_end(newly_added_node,3));
% 
% for i=2:joint_mst_no_of_datapoints
%     [~,idx]=min(potential_edge_lengths);
% 
%     % if(sum(potential_edges(idx,1)==I_new1(1:i-1))==0)
%     %     already_in_I=potential_edges(idx,2);
%     %     next_in_I=potential_edges(idx,1);
%     %     1
%     % else
%     %     already_in_I=potential_edges(idx,1);
%     %     next_in_I=potential_edges(idx,2);
%     %     2
%     % end
% 
%     already_in_I=potential_edges(idx,2);
%     next_in_I=potential_edges(idx,1)
% 
%     I_new1(i)=next_in_I;
%     %C_new1(i)=find(I_new1==already_in_I);
%     connecting_datapoint(i)=already_in_I;
%     cut_new1(i)=potential_edge_lengths(idx);
% 
%     potential_edges(idx,:)=[];
%     potential_edge_lengths(idx)=[];
% 
%     if(~isnan(edge_start_end(next_in_I,2)))
%         potential_edges=[potential_edges;joint_mst_edges1(edge_start_end(next_in_I,2):edge_start_end(next_in_I,3),:)];
%         potential_edge_lengths=[potential_edge_lengths;joint_mst_edge_lengths1(edge_start_end(next_in_I,2):edge_start_end(next_in_I,3))];
%     end
% end
% %toc
% 
% [~,C_new2]=ismember(connecting_datapoint,I_new1);
% 
