function mask = getStriatumMask()

    mask = '/ncf/gershman/Lab/scripts/helper/striatumMcGuire_mask.nii';
    
    if (exist(mask)~=2)
        error('mask appears to have moved to a different directory');
    end
   
    
end