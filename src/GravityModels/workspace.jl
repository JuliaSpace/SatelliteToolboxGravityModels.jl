## Description #############################################################################
#
# Workspace kept only for compatibility.
#
############################################################################################

"""
    Workspace(model::AbstractGravityModel; kwargs...) -> Workspace

Placeholder for the keyword `workspace` of the evaluation functions, which is ignored. The
buffers it used to hold are not necessary anymore, and it will be removed in the next
breaking release.
"""
struct Workspace
    Workspace(::AbstractGravityModel; kwargs...) = new()
end
