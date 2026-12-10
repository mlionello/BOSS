function repl_link(target, link)
% symbolic link at link to target, replacing a link made before
    repl_unlink(link);
    parent = fileparts(link);
    if ~isfolder(parent)
        mkdir(parent);
    end
    if system(sprintf('ln -s "%s" "%s"', target, link)) ~= 0
        error("could not link %s to %s", link, target);
    end
end
