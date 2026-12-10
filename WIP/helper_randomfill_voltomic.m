function [outarray, split, list, atom] = helper_randomfill_voltomic(...
    inarray,layers,iters,memvol,vesvec,memskel,vesvol,density,pix,opt)
%[outarray, split] = helper_randomfill(inarray,layers,iters,memvol,vesvec,memskel,vesvol,density,opt)
%shared function for adding particles randomly, used for generating models and adding distractors
arguments
    inarray (:,:,:) double
    layers %cell array of particle sets to be inserted
    iters %vector of iters equal to that of layers
    memvol = 0
    vesvec = 0 %is definitely janky
    memskel = 0 %4d array for membrane normal vectors
    vesvol = 0 %the other part of the jank
    density = 0.4 %vector of max densities equal to that of layers
    %opt.type = 'particle'
    pix = 0
    opt.graph = 0
    opt.memvol = 0
end
%atom.g = 0; %tmp backstop

if opt.graph==1 %graphical output of particles block
    try %first try to find a cts gui plot to ouput to
        gui = findall(0,'Name','ctsgui').RunningAppInstance.UIAxes;
    catch %if no cts gui found, output to a newly created figure axis
        gui = figure('Name','Placement Progress'); gui = gca;
        xlabel('Failed placements'); ylabel('Successful placements');
    end
    hold(gui,'off'); plot(gui,0,0,'.'); hold(gui,'on'); %clear any prior contents of the graph
end
if isstruct(layers), layers = {layers}; end

for ii=1:numel(layers)
namelist = [layers{ii}(:).id]; %vector collection of all ids instead of the former double loop
for i=1:numel(namelist)
    split.(namelist{i}) = zeros(size(inarray)); %initialize split models of target ids
    list.(namelist{i}) = zeros(0,3); % initialize object list (for coordinates/orientations)
    atom.(namelist{i}) = zeros(0,4);
end
end


ismem = 0;
if numel(size(vesvec))==4 %setup membrane skeletons/vesicle side maps
    ismem = 1;
    %disp('hit membrane check')
    %{
    %memvol = sum( cat(4,vesvol{:}) ,4); %this is terrible, they need to be one volume
    bw = bwdist(~memvol); %calculate distances inside the shape
    mask = rescale(imgradient3(bw))>0.5; %generate an inverse mask that approximates the border, minus the mid
    skel = (bw.*~mask)>max(bw,[],'all')/2-1; %apply the mask to the distance map and threshold edge noise
    skel = ctsutil('edgeblank',skel,2);
    skel = bwareaopen(skel,20); %clean any remaining outlier points
    %can skel be used to find normal vectors without needing centroid stored array?
    %}
    %memlocmap = memskel; %store map of valid locations inside the membrane
    %hackjob
    memlocmap = memskel.*vesvec(:,:,:,1).*vesvec(:,:,:,2).*vesvec(:,:,:,3);
    memlocmap = memlocmap~=0;
    init = [0,0,1]; %initial required orientation for memprots
    
    %inside/outside membrane localization maps
    nonmem = bwdist(inarray)>2; %locmap for all available area
    
    %find the largest component, assumed to be the background space
    CC = bwconncomp(nonmem);
    numpixels = cellfun(@numel,CC.PixelIdxList); %count pixels in each component
    [~,idx] = max(numpixels); %get the largest volume component from image
    memout = zeros(size(nonmem));
    
    memout(CC.PixelIdxList{idx}) = 1; %locmap for outside of vesicles
    memin = nonmem-memout; %locmap for inside vesicles    
    %numel(find(skel))/numel(skel) %check occupancy
end % membrane setup block end
%histogram(vesvec(vesvec~=0)) % check vectors histogram for approximate rectangularity
%sliceViewer(mout); figure(); sliceViewer(min); figure(); sliceViewer(memlocmap);
%sliceViewer(min+vesvec(:,:,:,1)); %check coverage of vectors over the skel

diagout = zeros(size(inarray,1),size(inarray,2),0);

for ww=1:numel(layers)
set = layers{ww}; err=1; %use the particles for the given layer, hopefully reduces indexing
counts = struct('s',0,'f',0); %initialize counts and get input size

%do minor cleanup of locmaps - removing islands, subtract the working array?
fprintf('Layer %i, attempting %i placements up to density %g:  \n',ww,iters(ww),density(ww))
%list number of particles in the layer?
for i=1:iters(ww)
    which = randi(numel(set)); 
    particle = set(which).vol; 
    
    %particle %% diag
    
    %precall more things so structs aren't called into so many times
    vols = set(which).vol; 
    flags = set(which).flags; 
    flags = (flags(randperm(length(flags)))); %randomize flag order for mixed usage
    
    %put split/group placement box after the type switch for efficiency and to make complex/memplex/assembly
    %more general schemes
    
    %locmap switch for getting randomized lists of potentially valid points
    %might need to use if/else instead to fulfill multiple conditions - lacking membranes etc
    
    %do need to fix that i broke membrane placements defaulting to everywhere
    %need some simple switch to ignore the membrane flag when no membrane exists
    %when no mem, remove the membrane flag?
    
    %locmaps into a struct so they can be directly selected by flags name indexing?
    %or use a funct for writing/reading the appropriate locmap? falls back to all when no membrane?
    %{
    switch set(which).type
        case {'memplex','membrane'} %placement into membrane
            locmap = memlocmap>0;
        case 'inmem' %inside vesicle volume
            locmap = min>0;
        case 'outmem' %only outside vesicles
            locmap = mout>0;
        otherwise %everything else goes into the global locmap
            locmap = bwdist(inarray)>2; %surprisingly very slow, just skip it? or faster method?
            %ind2sub not surprisingly is slow - fast vector replacement method?
            [x,y,z] = ind2sub(size(locmap),find(locmap>0)); %don't need >0, minor speed loss
            pts = [x,y,z];
    end
    %}
    %{
    if ismem==1 && ismember(set(which).type,{'memplex','membrane','inmem','outmem'})
        switch set(which).type
            case {'memplex','membrane'} %placement into membrane
                locmap = memlocmap==1;
            case 'inmem' %inside vesicle volume
                locmap = min==1;
            case 'outmem' %only outside vesicles
                locmap = mout==1;
        end
        
        %do membrane stuff
    else
        %locmap = bwdist(inarray)>2; %surprisingly very slow, just skip it? or faster method?
        %ind2sub not surprisingly is slow - fast vector replacement method?
        %locmap = ~inarray; %avoiding bwdist for speed here
        locmap = inarray==0; %faster than logical somehow
        
        %do placement testing and verification here?, place into splits and working array separately
    end
    %}
    
    %do final placement based on if there is a tform~=0 or theta/ax ~=0?
    %fallthrough for complex/assembly too
    %inherit complex/assembly/sum from some earlier check, assembly should check variable sumvol anyway
    %place the stuff at the end, either the final rot sumvol for non-plex and the tf/rots/ax/theta for plexes
    
    %org for new flag-based system:
    %switch for placement location to get locmap (mem,ves,cytosol, or any)
    locmap = fnflag(flags,{'membrane','vesicle','cytosol','any'}); %check if any special loc found
    %need a subfunct for parsing relevant flags and returning the first valid one
    if ismem==0
        locmap = inarray==0; %faster than logical? still relatively slow
        memix = matches(flags,'membrane'); flags(memix) = [];
    elseif ismem==1 && matches(locmap,{'membrane','vesicle','cytosol'})
        %this switch needs a better expression, multiple locations should work (for membrane+else)
        %membrane-centering not placed inside membrane does a neat near-membrane localization
        switch locmap
            case 'membrane' %placement into membrane
                locmap = memlocmap==1;
            case 'vesicle' %inside vesicle volume
                locmap = memin==1;
            case 'cytosol' %only outside vesicles
                locmap = memout==1;
        end
        %sliceViewer(locmap);
    else %either when no mem or when special loc flag not taken ('any' used to allow mem+any placement)
        locmap = inarray==0; %faster than logical somehow
    end
    
    %temporary catch to use flags to run the old placement types
    classtype = fnflag(flags,{'membrane','bundle','cluster'});
    if strcmp(classtype,'NA')
        classtype = 'single';
    end
    
    awrite =  {}; %clear existing data in atomic write steps
    
    switch classtype
        case 'bundle'
        [inarray, split, counts] = radialfill(inarray,set(which),18,split,counts);
        
        case 'cluster'
        sub = randi(numel(particle)); %get random selection from the group
        [rot,tform,loc,err,com] = testplace2(inarray,locmap,set(which).vol{sub},3);
        counts.f = counts.f + err; counts.s = counts.s + abs(err-1);
        if err==0 %on success, place in splits and working array
            %counts.s=counts.s+1;
            [inarray] = helper_arrayinsert(inarray,rot,loc);
            split.(set(which).id{sub}) = helper_arrayinsert(split.(set(which).id{sub}),rot,loc);
            list.(set(which).id{sub})(end+1,:) = com;
            %generate list of random points near loc
            num = 12;
            r = abs(randn(1,num)).*mean(size(set(which).vol{sub}))+mean(size(set(which).vol{sub}))/2-1;
            az = rand(1,num)*360; el = rand(1,num)*360;
            [x,y,z] = sph2cart(az,el,abs(r));
            clusterpts = round([x;y;z]')+loc;
            
            awrite{1,1} = sub; % record placement data
            awrite{1,2} = (com-0.5)*pix;
            awrite{1,3} = tform.T(1:3,[2,1,3]);
            %awrite(2,:) = awrite(1,:); % diagnostic double intensity initial placement
            
            %loop through points and try to place them
            for j=1:size(clusterpts,2)
                sub = randi(numel(particle)); %new random member
                
                tform = randomAffine3d('Rotation',[0 360]); %generate random rotation matrix
                rot = imwarp(set(which).vol{sub},tform); %generated rotated particle
                [inarray,errc] = helper_arrayinsert(inarray,rot,clusterpts(j,:),'nonoverlap'); %test place
                if errc==0 %if nonoverlap record and add to split
                    counts.s=counts.s+1;
                    split.(set(which).id{sub}) = helper_arrayinsert(split.(set(which).id{sub}),rot,clusterpts(j,:));
                    com = clusterpts(j,:)+round(size(set(which).vol{sub}));
                    com = clusterpts(j,:)+round(size(rot)/2);
                    list.(set(which).id{sub})(end+1,:) = com;
                    
                    qq = size(awrite,1)+1; % tmp index as end borks indexing
                    awrite{qq,1} = sub; % record placement data for rest of cluster
                    awrite{qq,2} = (com-0.5)*pix;
                    awrite{qq,3} = tform.T(1:3,[2,1,3]);
                end
            end
        end
        
        case 'membrane'
            %need a more efficient tester subfunct
            [rot,loc,op,err,tloc] = testmem(inarray,locmap,set(which),vesvec,vesvol,memvol,6);
            if vesvec(tloc(1),tloc(2),tloc(3),3)==0
                err=1; fprintf('q');
            end
            counts.f = counts.f + err; counts.s = counts.s + abs(err-1);
            %tloc
            %locmap(tloc(1),tloc(2),tloc(3))
            %vesvec(tloc(1),tloc(2),tloc(3),:)
            %{
            if locmap(tloc(1),tloc(2),tloc(3))~=1 
                tloc
                disp(locmap(tloc(1),tloc(2),tloc(3)))
            end
            %
            if vesvec(tloc(1),tloc(2),tloc(3),3)==0 && err==0
                vesvec(tloc(1),tloc(2),tloc(3),:)
                locmap(tloc(1),tloc(2),tloc(3))
                memskel(tloc(1),tloc(2),tloc(3))
                memlocmap(tloc(1),tloc(2),tloc(3))
                bbloc = [tloc(1),tloc(2),tloc(3)]
                bbins = ones(5,5,5)*1;
                emap = helper_arrayinsert(memlocmap,bbins,bbloc-2);
                sliceViewer(emap);
                %ggg/0 %to break it
            end
            %}
            %sliceViewer(rot);
            %fprintf('1')
            if err==0
                %fprintf('2')
                [inarray] = helper_arrayinsert(inarray,rot,loc); %write sum to working array
                if ismem==1 %&& strcmp(set(which).type,'inmem') %reduce inmem/outmem maps if present
                    [memlocmap] = helper_arrayinsert(memlocmap,-imbinarize(rot),loc); %reduce mem loc map
                    [memin] = helper_arrayinsert(memin,-rot,loc);
                    [memout] = helper_arrayinsert(memout,-rot,loc);
                    %elseif ismem==1 %&& strcmp(set(which).type,'outmem')
                end
                %actually write to the split arrays
                if any(strcmp(fnflag(flags,{'complex','assembly'}),{'complex','assembly'}))
                    members = 1:numel(set(which).vol);
                    for t=members %rotate and place each component of complex
                        list.(set(which).id{t})(end+1,:) = tloc;
                        spinang = op{1}; theta = op{2}; rotax = op{3};
                        spin = imrotate3(set(which).vol{t},spinang,init);
                        rot = imrotate3(spin,theta,[rotax(2),rotax(1),rotax(3)]);
                        %rot = imwarp(set(which).vol{t},tform);
                        %need to do the rotation for each individual component
                        split.(set(which).id{t}) = helper_arrayinsert(split.(set(which).id{t}),rot,loc);
                    end
                else %membrane only designation, place the already rotated sumvol
                    split.(set(which).id{1}) = helper_arrayinsert(split.(set(which).id{1}),rot,loc);
                    %just write the sumvol to the split array
                end
            end
            
        case 'single'
            %distinguish between group/single/complex? sumvol missing could bork stuff
            %need a merge version so a complex-style model is placed into only a single split
            if any(ismember(flags,{'complex','assembly'}))
                sub = 0; %how to do subvol stuff?
                sumvol = set(which).sumvol;
            else
                sub = randi(numel(particle));
                sumvol = set(which).vol{sub};
            end
            
            [rot,tform,loc,err,com] = testcyto(inarray,locmap,sumvol,4);
            counts.f = counts.f + err; counts.s = counts.s + abs(err-1);
            
            if err==0 %on success, place in splits and working array
                [inarray] = helper_arrayinsert(inarray,rot,loc);
                
                awrite{1,1} = sub;
                awrite{1,2} = (com-0.5)*pix; % convert from voxel to angstrom coordinate
                awrite{1,3} = tform.T(1:3,[2,1,3]);
                if sub~=0
                    split.(set(which).id{sub}) = helper_arrayinsert(split.(set(which).id{sub}),rot,loc);
                    list.(set(which).id{sub})(end+1,:) = com;
                else
                    [split] = fnsplitplace(split,set(which).vol,set(which).id,flags,loc,{tform});
                    list = fnlist(list,set(which),com);
                end
                if ismem==1 && strcmp(set(which).type,'vesicle')
                    [memin] = helper_arrayinsert(memin,-rot,loc);
                elseif ismem==1 && strcmp(set(which).type,'cytosol')
                    [memout] = helper_arrayinsert(memout,-rot,loc);
                end
            end
            
            % need to replace individual array/list write to unified system for single/plex/assembly
            % placement methods need to generate a list of objects
            % coords, transforms, and index - index 0 for plex/assembly
            % assembly randomizer mode in write function, not initial placement method
    end
    for zz=1:size(awrite,1)
        sub = awrite{zz,1};
        acom = awrite{zz,2};
        tform = awrite{zz,3}; % might need nested tforms to make bundles/mems work
        %if size(awrite,1)>1; awrite, end
        if sub~=0
            %split.(set(which).id{sub}) = helper_arrayinsert(split.(set(which).id{sub}),rot,loc);
            %list.(set(which).id{sub})(end+1,:) = com;
            
            arot = set(which).adat{sub};
            %arot(:,1:3) = arot(:,[2,1,3])*awrite{1,3}(:,[2,1,3])+acom*pix-0;
            arot(:,1:3) = arot(:,[2,1,3])*tform+acom;
            atom.(set(which).id{sub}) = [atom.(set(which).id{sub});arot];
        else % for complex write all subs
            %[split] = fnsplitplace(split,set(which).vol,set(which).id,flags,loc,{tform});
            %list = fnlist(list,set(which),com);
            %list.(set(which).id)(end+1,:) = com;
            
            for sub=1:numel(set(which).adat)
                arot = set(which).adat{sub};
                arot(:,1:3) = arot(:,[2,1,3])*tform+acom;
                atom.(set(which).id{sub}) = [atom.(set(which).id{sub});arot];
            end
        end
        %if any(ismember(flags,{'complex','assembly'}))
    end
    
    %update locmaps in the classtype switch or after it?
    %switch for plex vs single placement somewhere below
    %needs to get the relevant tform for non-mem, and spin+theta+ax for membrane
    %loop through the relevant vols, also inherited from above 
    %can placement into splits be made a subfunct?
    
    %if rem(i,25)==0, fprintf('%i,',counts.s), end
    if rem(i,round(iters(ww)/25))==0, fprintf('%i,',counts.s), end %update placed in 5% iter increments
    %if rem(i,600)==0, fprintf('\n'), end
    
    if rem(i,5)==0 && rem(counts.s,3)==0 %filter to prevent the slower IF from running so often
    if nnz(inarray)/numel(inarray)>density, fprintf('Density limit reached.'), break, end, end
    
    if opt.graph==1 %draw progress graph continuously when used
        plot(gui,counts.f,counts.s,'.'); drawnow;
    end
    
    %{
    if err==0 %diagnostic incremental fill image through mid slice
        diagout(:,:,end+1) = memlocmap(:,:,end/2);
    end
    %}
end

fprintf('\nPlaced %i particles, failed %i attempted placements, final density %g\n',...
    counts.s,counts.f,nnz(inarray)/numel(inarray))

end
%sliceViewer(diagout>0);
%WriteMRC(diagout,10,'diagaccumarray.mrc');
%list % distract is empty for some reason? lucky all membrane run - add bundle/cluster/mem to list
outarray = zeros(size(inarray)); splitnames = fieldnames(split);
for i=1:numel(splitnames)
    outarray = outarray+split.(splitnames{i});
end

end


% internal functions
%
function [flags] = fnflag(flags,set)
hits = flags(matches(flags,set));
hits{end+1} = 'NA'; %fill with string to avoid empty vector errors and make clear no flag found
flags = hits{1};
end
%need to make this either fetch the flag, or test if the flag is present and return a logical

function list = fnlist(list,set,com)
f = (set.id);
for i=1:numel(f)
    list.(set.id{i})(end+1,:) = com;
end
end

%placement testing for cytosol proteins
function [rot,tform,loc,err,com] = testcyto(inarray,locmap,particle,retry)
for retry=1:retry
    tform = randomAffine3d('Rotation',[0 360]); %generate random rotation matrix
    rot = imwarp(particle,tform); %generated rotated particle
    com = ctsutil('findloc',locmap);
    loc = round(com-size(rot)/2);
    [inarray,err] = helper_arrayinsert(inarray,rot,loc,'overlaptest');
    if err==0, break; end
end
end

%placement testing for membrane proteins - TBD
function [rot,com,op,err,loc] = testmem(inarray,locmap,particle,vescen,vesvol,memvol,retry)
init = [0,0,1]'; %not imported from top-level function
%vesvec currently being used to bring in 4d membrane nvecs
for r=1:retry
    %r
    [loc,fb] = ctsutil('findloc',locmap);
    if fb>=100000 && r<retry, err=1; continue; end
    %disp('postloc')
    %[k] = dsearchn(vescen,loc); %nearest vesicle center and distance to it
    %targ = loc-vescen(k,:); targ = targ/norm(targ); %get target location as if from origin and unitize
    
    k = vesvol(loc(1),loc(2),loc(3)); %extract vesicle label ID and normal vector from storage arrays
    %targ = [vescen(loc(1),loc(2),loc(3),1),vescen(loc(1),loc(2),loc(3),2),vescen(loc(1),loc(2),loc(3),3)]';
    %shrink by a 1:3 in 4th dim, and do a linear->vector replace?
    targ = vescen(loc(1),loc(2),loc(3),1:3); targ = targ(:); %get normal vector to the membrane
    %{
    if all(targ==0)
        loc
        continue
    end
    %}
    % current issue, targ is always 000 - membrane vecs broken where in the chain?
    
    rotax=cross(init,targ); %compute the normal axis from the rotation angle
    theta = acosd( dot(init,targ) ); %compute angle between initial pos and final pos
    
    spinang = rand*180;
    spin = imrotate3(particle.sumvol,spinang,init'); %rotate axially before transform to target location
    rot = imrotate3(spin,theta,[rotax(2),rotax(1),rotax(3)]); %rotate to the final position
    
    tdest = inarray-(vesvol==k).*memvol; %remove current membrane from the array to prevent overlap
    %sliceViewer((vesvol==k).*memvol);
    com = round(loc-size(rot)/2);
    [~,err] = helper_arrayinsert(tdest,rot,com,'overlaptest');
    %err=0; %diagnostic
    op = {spinang,theta,rotax}; %store operation vals for placing via complex
    if err==0, break; end
end
end

%placement into splitvols - currently only solubles
function [split] = fnsplitplace(split,vols,id,flags,loc,op)
%one vol neeeds one name, places to the given split
%otherwise needs all the vols and names, then does complex/assembly member stuff
%for normals, op needs to be a tform
%for mem, opt needs to be [spin ax theta]
if numel(vols)==1
    split.(id) = helper_arrayinsert(split.(id),vols,loc);
else
    %if plex, need to loop through and place
    members = 2:numel(vols);
    flags = fnflag(flags,{'assembly','complex'});
    if strcmp(flags,'assembly')
        members = members(randperm(length(members)));
        if numel(members)>1, members = members(randi(numel(members)+1):end); end
    end
    %loop through and place members
    members = [1,members]; 
    for t=members %rotate and place each component of complex
        rot = imwarp(vols{t},op{1});
        split.(id{t}) = helper_arrayinsert(split.(id{t}),rot,loc);
    end
end

end

%preliminary internal function for initial placement testing
function [rot,tform,loc,err] = testplace(inarray,particle,retry)
for retry=1:retry
    tform = randomAffine3d('Rotation',[0 360]); %generate random rotation matrix
    rot = imwarp(particle,tform); %generated rotated particle
    loc = round( rand(1,3).*size(inarray)-size(rot)/2 ); %randomly generate test position
    [inarray,err] = helper_arrayinsert(inarray,rot,loc,'overlaptest');
    if err==0, break; end
end
end

%updated testplace subfunct, need renaming. old one still needed for radial/cluster old stuff
%replace again to get flag system working efficiently and neatly
function [rot,tform,loc,err,com] = testplace2(inarray,locmap,particle,retry)
for retry=1:retry
    tform = randomAffine3d('Rotation',[0 360]); %generate random rotation matrix
    rot = imwarp(particle,tform); %generated rotated particle
    %loc = round( rand(1,3).*size(inarray)-size(rot)/2 ); %randomly generate test position
    com = ctsutil('findloc',locmap);
    loc = round(com-size(rot)/2);
    [inarray,err] = helper_arrayinsert(inarray,rot,loc,'overlaptest');
    if err==0, break; end
end
end

%need to update radial to start normally, then only call the subfunct for the radials
%radial internal func
function [inarray,split,counts] = radialfill(inarray,bundle,n,split,counts)
% need flag to place all parts of a complex instead of each model on its own
if any(ismember(bundle.flags,'complex'))
    plex=1; 
    [primary,tform,init,err] = testplace(inarray,bundle.sumvol,4);
    %n=round(n*1.5+1); % increase bundle size deprec
else
    plex=0;
    which = randi(numel(bundle.vol));
    [primary,tform,init,err] = testplace(inarray,bundle.vol{which},4);
end

%which = randi(numel(bundle.vol));
%replacement for redundant initial test code, using 4 tries (might need more to balance out bundles)
%[primary,tform,init,err] = testplace(inarray,bundle.vol{which},4);

if err==0
    counts.s=counts.s+1;
    [inarray] = helper_arrayinsert(inarray,primary,init);
    if plex==1
        for p=1:numel(bundle.vol)
            tmp = imwarp(bundle.vol{p},tform);
            split.(bundle.id{p}) = helper_arrayinsert(split.(bundle.id{p}),tmp,init);
        end
    else
        split.(bundle.id{which}) = helper_arrayinsert(split.(bundle.id{which}),primary,init);
    end
elseif err==1
    counts.f=counts.f+1;
end

if err==0 %don't try radial if primary not placed
[vec] = shapeaxis(primary);
vecfix = [vec(2) vec(1) vec(3)]; %infuriating vector refactoring for use in arrays
p = null(vecfix)'; %get horizontal components of normal plane, alternatively could use svd

%theta = rand(1,n)*2*pi; %randomized points %theta = (0:1/n:1)*2*pi; %fixed points
ri = regionprops3(imbinarize(rescale(primary)),'PrincipalAxisLength');
len = ri.PrincipalAxisLength(1);
ri = sum(ri.PrincipalAxisLength(2:3))/4; %initial object radius, 1/4 sum of diameters
rs = zeros(1,numel(bundle.vol));

%loop to tform the parts instead of doing them every time again
for i=1:numel(bundle.vol)
    bundle.vol{i} = imwarp(bundle.vol{i},tform);
    props = regionprops3(imbinarize(rescale(bundle.vol{i})),'PrincipalAxisLength');
    rs(i) = sum(props.PrincipalAxisLength(2:3))/4; %current obj radius, other half of radial distance
end
if plex ==1
    bundle.sumvol = imwarp(bundle.sumvol,tform);
    rs(1:numel(rs)) = ri;
end

initcenter = size(primary)/2+init;
cum = 0; r = 0;
%fprintf('\n')
for i=1:n
    %fprintf('%i,',i)
    which = randi(numel(bundle.vol)); %randomize index of the bundle member to place
    if plex==1
        sec = bundle.sumvol;
    else
        sec = bundle.vol{which};
    end
    %extract the selected volume
    rotang = randi(360);
    rot = imrotate3(sec,rotang,vec); %randomly rotate around its axis for variability
    
    theta = rand*2*pi; %random points for variety
    rad = (r+ri+rs(which)); %get radial distance for the attempt from component radii and accumulated disp
    radial = rad*(p(1,:)*cos(theta)+p(2,:)*sin(theta)); %generate radial vector with radius and null vecs
    slide = (rand-0.5)*len*vecfix; %random displacement along axis direction
    loc = round(initcenter-size(rot)/2-(radial+slide));
    
    %[inarray,err] = helper_arrayinsert(inarray,rot,loc,'nonoverlap');
    [~,err] = helper_arrayinsert(inarray,rot,loc,'overlaptest');
    %fprintf('%i, %g\n',err,r)
    %err = 0; % force placements
    if err==0
        %fprintf('1')
        [inarray] = helper_arrayinsert(inarray,rot,loc);
        if plex==1
            for j=1:numel(bundle.vol)
                %disp(sum(split.(bundle.id{j}),'all'))
                %fprintf('\n')
                rot = imrotate3(bundle.vol{j},rotang,vec);
                split.(bundle.id{j}) = helper_arrayinsert(split.(bundle.id{j}),rot,loc);
                %disp('a')
                %disp(sum(split.(bundle.id{j}),'all'))
            end
            %disp('b')
        else
            split.(bundle.id{which}) = helper_arrayinsert(split.(bundle.id{which}),rot,loc);
        end
        cum=0; counts.s=counts.s+1;
    elseif cum>(n/2-1)
        %fprintf('2')
        break
    else
        %fprintf('0')
        cum = cum+1; r=r+(rs(which)+ri)*cum/20; counts.f=counts.f+1;
    end
    
end
end

end