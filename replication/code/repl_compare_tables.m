function bad = repl_compare_tables(mine, pub, keys, varargin)
% columns of pub that differ from mine in the rows with the same keys: numbers outside abs + rel * |pub|, texts that
% are not equal, rows of pub that mine lacks (named as the key); 'skip' lists columns left out
    p = inputParser;
    p.addParameter('skip', strings(1, 0));
    p.addParameter('abs', 1e-6);
    p.addParameter('rel', 1e-3);
    p.parse(varargin{:});
    keys = string(keys);
    columns = setdiff(string(pub.Properties.VariableNames), [keys, string(p.Results.skip)], 'stable');
    columns = columns(ismember(columns, string(mine.Properties.VariableNames)));
    bad = strings(1, 0);
    mine_key = key_of(mine, keys);
    pub_key = key_of(pub, keys);
    for r = 1:height(pub)
        i = find(mine_key == pub_key(r), 1);
        if isempty(i)
            bad(end + 1) = "row " + pub_key(r); %#ok<AGROW>
            continue
        end
        for col = columns
            a = mine.(col)(i);
            b = pub.(col)(r);
            if isnumeric(a) && isnumeric(b)
                same = (isnan(a) && isnan(b)) || abs(a - b) <= p.Results.abs + p.Results.rel * abs(b);
            else
                same = (ismissing(a) && ismissing(b)) || string(a) == string(b);
            end
            if ~same
                bad(end + 1) = col; %#ok<AGROW>
            end
        end
    end
    bad = unique(bad, 'stable');
end

function k = key_of(T, keys)
    k = repmat("", height(T), 1);
    for c = keys
        k = k + "|" + string(T.(c));
    end
end
