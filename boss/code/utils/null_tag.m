function tag = null_tag(null_type)
% file name suffix of the null: empty for circshift, so old names stay
arguments
    null_type (1,1) string {mustBeMember(null_type, ["shuffle", "circshift"])}
end
    if null_type == "circshift"
        tag = "";
    else
        tag = "_shuffle";
    end
end
