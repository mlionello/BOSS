function repl_unlink(link)
% removes a link, or a folder holding only links; a real folder with data is left alone with an error
    if system(sprintf('test -L "%s"', link)) == 0
        system(sprintf('rm "%s"', link));
    elseif isfolder(link)
        entries = dir(link);
        entries = entries(~ismember({entries.name}, {'.', '..'}));
        is_link = arrayfun(@(e) system(sprintf('test -L "%s"', fullfile(link, e.name))) == 0, entries);
        if ~all(is_link)
            error("%s holds data of its own, delete it by hand.", link);
        end
        system(sprintf('rm -r "%s"', link));
    elseif isfile(link)
        error("%s is a file, delete it by hand.", link);
    end
end
