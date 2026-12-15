function run = get_run(subj_id, run_id)

    conn = repro_mongo();

    query = sprintf('{"subj_id": "%d", "run_id": %d}', subj_id, run_id); % in python we index runs from 0 (but not subjects) 

    run = find(conn, 'runs', 'query', query);
    assert(length(run) == 1);
