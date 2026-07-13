
function [C_kdt,I_kdt,cut_kdt]=kDTVAT(x,K,Idx,D);
    [n,p]=size(x);
    
    % tic
    % Mdl = KDTreeSearcher(x);
    % [Idx,D] = knnsearch(Mdl,x,'K',K);
    % toc
    
    nn_idx=Idx;
    nn_K_dist=D;
    
    
    I_kdt_idx=zeros(n,K);
    I_kdt_idx_idx=zeros(n,1)+1;
    for i=1:n*K
        I_kdt_idx(Idx(i),I_kdt_idx_idx(Idx(i)))=i;
        I_kdt_idx_idx(Idx(i))=I_kdt_idx_idx(Idx(i))+1;
    end
    
    Idx_from_nn=Idx(:,1);
    D_from_nn=D(:,1);
    
    non_nan_Idx_from_nn=zeros(1,n)<1;

    I_kdt=zeros(n,1);
    I_kdt(1)=1;

    tmp=I_kdt_idx(I_kdt(1),:);
    tmp(tmp==0)=[];
    Idx(tmp)=NaN;
    D(tmp)=NaN;

    Idx_from_nn_idx=Idx_from_nn==I_kdt(1);
    Idx_from_nn(Idx_from_nn_idx)=NaN;
    D_from_nn(Idx_from_nn_idx)=NaN;

    cut_kdt=zeros(n,1);

    C_kdt=zeros(n,1);
    C_kdt(1)=1;
    
    for i=1:n-1
        current_mst_points=I_kdt(1:i);

        tmp1=find(non_nan_Idx_from_nn(current_mst_points)==1);
        for j=1:length(tmp1)
            if(isnan(Idx_from_nn(current_mst_points(tmp1(j)))))
                Lia = ~isnan(Idx(I_kdt(tmp1(j)),:));
                tmp=find(Lia==1,1);
                if(~isempty(tmp))
                    Idx_from_nn(current_mst_points(tmp1(j)))=Idx(I_kdt(tmp1(j)),tmp);
                    D_from_nn(current_mst_points(tmp1(j)))=D(I_kdt(tmp1(j)),tmp);
                else
                    non_nan_Idx_from_nn(current_mst_points(tmp1(j)))=0;
                end
            end
        end
        
        [D_from_nn_min, D_from_nn_min_idx]=min(D_from_nn(current_mst_points));

        if(isnan(D_from_nn_min))

            cp=20;
            [m_current_mst_points,~] = samplePlus(x(current_mst_points,:),cp);
            not_in_current_mst_points=setdiff(1:n,current_mst_points);
            [m_not_in_current_mst_points,~] = samplePlus(x(not_in_current_mst_points,:),cp);
            
            [D_jump]=distance2(x(current_mst_points(m_current_mst_points),:),x(not_in_current_mst_points(m_not_in_current_mst_points),:));
            [value, index] = min(D_jump(:));
            [row, col] = ind2sub(size(D_jump), index);
            
            I_kdt(i+1)=not_in_current_mst_points(m_not_in_current_mst_points(col));
            cut_kdt(i+1)=value;
            C_kdt(i+1)=m_current_mst_points(row);
            
            % figure;
            % hold all;
            % scatter(x(current_mst_points,1),x(current_mst_points,2),20,'r','filled');
            % scatter(x(current_mst_points(m_current_mst_points),1),x(current_mst_points(m_current_mst_points),2),30,'y','filled');
            % scatter(x(current_mst_points(m_current_mst_points(row)),1),x(current_mst_points(m_current_mst_points(row)),2),20,'m','filled');
            %
            % scatter(x(not_in_current_mst_points,1),x(not_in_current_mst_points,2),20,'b','filled');
            % scatter(x(not_in_current_mst_points(m_not_in_current_mst_points),1),x(not_in_current_mst_points(m_not_in_current_mst_points),2),30,'g','filled');
            % scatter(x(not_in_current_mst_points(m_not_in_current_mst_points(col)),1),x(not_in_current_mst_points(m_not_in_current_mst_points(col)),2),20,'m','filled');
            %
            % plot([x(I_kdt(i+1),1) x(I_kdt(C_kdt(i+1)),1)],[x(I_kdt(i+1),2) x(I_kdt(C_kdt(i+1)),2)],'k');
            
            %clear Idx1 D1;
        else
            I_kdt(i+1)=Idx_from_nn(current_mst_points(D_from_nn_min_idx));
            cut_kdt(i+1)=D_from_nn_min;
            C_kdt(i+1)=D_from_nn_min_idx;
        end

        % if(I(i+1)~=I_kdt(i+1))
        %     1
        % end
        % if(C(i+1)~=C_kdt(i+1))
        %     2
        % end
        % if(abs(cut(i+1)-cut_kdt(i+1))>10e-5)
        %     3
        % end

        tmp=I_kdt_idx(I_kdt(i+1),:);
        tmp(tmp==0)=[];
        Idx(tmp)=NaN;
        D(tmp)=NaN;

        Idx_from_nn_idx=Idx_from_nn==I_kdt(i+1);
        Idx_from_nn(Idx_from_nn_idx)=NaN;
        D_from_nn(Idx_from_nn_idx)=NaN;

    end
end