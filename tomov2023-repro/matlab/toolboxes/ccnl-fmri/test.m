function [Xx, Udiag] = test(SPM)
        regressor = 'xRU^';

        fMRI_T     = SPM.xBF.T;
        fMRI_T0    = SPM.xBF.T0;

        % beta series design matrix -- from spm_fMRI_design
        Xx    = [];
        for r = 1:length(SPM.nscan)
            %-Number of scans for this session
            %----------------------------------------------------------------------
            k = SPM.nscan(r);

            %-Get inputs, neuronal causes or stimulus functions U
            %----------------------------------------------------------------------
            U = spm_get_ons(SPM,r);

            % find regressor we want to decode
            found = false;
            for i = 1:length(U)
                if any(contains(U(i).name, regressor))
                    U = U(i);
                    found = true;
                    break;
                end
            end
            assert(found, 'Did not find regressor in U');

            % diaginalize it, so we can extract beta series
            % see spm_get_ons.m
            clear Udiag;
            for i = 1:length(U.ons)
                Udiag(i).name = {[U.name{1}, '_________', num2str(i)]};
                Udiag(i).ons = U.ons(i);
                Udiag(i).dur = U.dur(i);
                Udiag(i).P(1).name = 'none';
            end

            SPM.Sess(r).U = Udiag;
            Udiag = spm_get_ons(SPM,r);
            SPM.Sess(r).U = U;

            %-Convolve stimulus functions with basis functions
            %----------------------------------------------------------------------
            [X,Xn,Fc] = spm_Volterra(Udiag, SPM.xBF.bf, SPM.xBF.Volterra);

            %-Resample regressors at acquisition times (32 bin offset)
            %----------------------------------------------------------------------
            if ~isempty(X)
                X = X((0:(k - 1))*fMRI_T + fMRI_T0 + 32,:);
            end

            %-Append into Xx
            %======================================================================
            Xx = blkdiag(Xx,X);
        end

        % filter & whiten; from spm_spm.m
        xKXs = spm_sp('Set',spm_filter(SPM.xX.K,SPM.W * xX));
        xKXs.X      = full(xX.xKXs.X);
        pKX         = spm_sp('x-',xX.xKXs);

        beta        = pKX * dec{s};

        deconv = beta;
