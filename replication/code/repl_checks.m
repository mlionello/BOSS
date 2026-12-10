classdef repl_checks < handle
% pass/fail table of one replication step, every check compares a value of this run
% with a published or a reference one
    properties (SetAccess = private)
        step string
        out_dir string
        rows = cell(0, 5)
    end

    methods
        function obj = repl_checks(step, out_dir)
            obj.step = string(step);
            obj.out_dir = string(out_dir);
            if ~isfolder(obj.out_dir)
                mkdir(obj.out_dir);
            end
        end

        function equal(obj, name, got, expected, note)
            if nargin < 5, note = ""; end
            ok = isequal(got, expected);
            if ~ok && isnumeric(got) && isnumeric(expected)
                ok = isequaln(double(got), double(expected));
            end
            obj.add(name, ternary(ok, "PASS", "FAIL"), got, expected, note);
        end

        function close(obj, name, got, expected, varargin)
            % close(name, got, expected, 'abs', a, 'rel', r, 'note', text)
            p = inputParser;
            p.addParameter('abs', 0);
            p.addParameter('rel', 0);
            p.addParameter('note', "");
            p.parse(varargin{:});
            got = double(got);
            expected = double(expected);
            if isempty(got) || isempty(expected)
                obj.add(name, "FAIL", got, expected, "no value to compare");
                return
            end
            if ~isequal(size(got), size(expected)) && ~isscalar(expected)
                obj.add(name, "FAIL", got, expected, "sizes differ " + mat2str(size(got)) + " vs " + mat2str(size(expected)));
                return
            end
            dev = abs(got - expected);
            allowed = p.Results.abs + p.Results.rel * abs(expected);
            ok = all(dev(:) <= allowed(:) | (isnan(got(:)) & isnan(expected(:))));
            note = string(p.Results.note);
            if numel(dev) > 1
                note = strtrim(note + sprintf(" max deviation %.3g", max(dev(:))));
            end
            obj.add(name, ternary(ok, "PASS", "FAIL"), got, expected, note);
        end

        function within(obj, name, got, lo, hi, note)
            if nargin < 6, note = ""; end
            got = double(got);
            ok = ~isempty(got) && all(got(:) >= lo & got(:) <= hi);
            if isempty(got)
                note = "no value to compare";
            end
            obj.add(name, ternary(ok, "PASS", "FAIL"), got, sprintf("[%.6g, %.6g]", lo, hi), note);
        end

        function ok = holds(obj, name, condition, note)
            if nargin < 4, note = ""; end
            ok = logical(condition);
            obj.add(name, ternary(ok, "PASS", "FAIL"), ok, true, note);
        end

        function info(obj, name, got, note)
            if nargin < 4, note = ""; end
            obj.add(name, "INFO", got, "", note);
        end

        function skip(obj, name, why)
            obj.add(name, "SKIP", "", "", why);
        end

        function status = finish(obj)
            status_col = string(obj.rows(:, 2));
            n = @(s) nnz(status_col == s);
            T = cell2table(obj.rows, 'VariableNames', {'check', 'status', 'got', 'expected', 'note'});
            writetable(T, fullfile(obj.out_dir, "checks.csv"));
            fprintf("\n== %s: %d PASS, %d FAIL, %d SKIP, %d INFO (table in %s)\n", obj.step, n("PASS"), n("FAIL"), ...
                n("SKIP"), n("INFO"), fullfile(obj.out_dir, "checks.csv"));
            status = 0;
            if n("FAIL") > 0
                status = 2;
                fprintf("   failed: %s\n", strjoin(string(obj.rows(status_col == "FAIL", 1)), "; "));
            end
        end
    end

    methods (Access = private)
        function add(obj, name, status, got, expected, note)
            obj.rows(end + 1, :) = {char(name), char(status), char(fmt(got)), char(fmt(expected)), char(string(note))};
            fprintf("[%s] %s: %s", status, obj.step, name);
            if status ~= "SKIP"
                fprintf("  got %s", fmt(got));
                if strlength(fmt(expected)) > 0
                    fprintf("  expected %s", fmt(expected));
                end
            end
            if strlength(string(note)) > 0
                fprintf("  (%s)", string(note));
            end
            fprintf("\n");
        end
    end
end

function s = fmt(x)
    if isstring(x) || ischar(x)
        s = strjoin(string(x), ", ");
    elseif islogical(x) && isscalar(x)
        s = string(x);
    elseif isnumeric(x) && isscalar(x)
        s = string(sprintf("%.6g", x));
    elseif isnumeric(x) || islogical(x)
        if numel(x) <= 6
            s = string(mat2str(double(x), 5));
        else
            s = string(sprintf("%s vector, range %.4g to %.4g", mat2str(size(x)), min(x(:)), max(x(:))));
        end
    else
        s = string(class(x));
    end
end

function out = ternary(cond, a, b)
    if cond
        out = a;
    else
        out = b;
    end
end
