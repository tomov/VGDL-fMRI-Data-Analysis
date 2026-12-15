function conn = repro_mongo()
% REPRO_MONGO  Connect to the MongoDB holding the behavioral data
% (restore behavior/dump from the OpenNeuro dataset with `mongorestore`).
% Configure with environment variables (defaults: localhost, no auth):
%   TOMOV2023_MONGO_HOST, TOMOV2023_MONGO_PORT, TOMOV2023_MONGO_DB,
%   TOMOV2023_MONGO_USER, TOMOV2023_MONGO_PASSWORD
% Requires MATLAB's Database Toolbox MongoDB interface. Most tier-1/2 code
% paths read cached .mat files instead and never call this.
    % Tier 2 must never touch MongoDB: TOMOV2023_MONGO=off makes every caller fall back to its
    % shipped cache (vgdl_create_multi, get_regressors, ...), or fail loudly if the cache is missing.
    if strcmpi(getenv('TOMOV2023_MONGO'), 'off')
        error('repro:nomongo', 'MongoDB disabled (TOMOV2023_MONGO=off); a required cache file is missing.');
    end
    host = getenv_default('TOMOV2023_MONGO_HOST', '127.0.0.1');
    port = str2double(getenv_default('TOMOV2023_MONGO_PORT', '27017'));
    db   = getenv_default('TOMOV2023_MONGO_DB', 'heroku_7lzprs54');
    user = getenv('TOMOV2023_MONGO_USER');
    if isempty(user)
        conn = mongo(host, port, db);
    else
        conn = mongo(host, port, db, 'UserName', user, 'Password', getenv('TOMOV2023_MONGO_PASSWORD'));
    end
end

function v = getenv_default(name, default)
    v = getenv(name);
    if isempty(v), v = default; end
end
