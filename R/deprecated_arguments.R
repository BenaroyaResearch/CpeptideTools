# Internal helper for arguments that have been renamed. The old name stays in the function
# definition for now (defaulting to NULL), so existing code keeps working. It is listed last in the
# usage, with an @param entry marked "Deprecated" pointing to the new name.

# Return the value to use for a renamed argument.
#   new_value: the value of the argument under its new name (may be its default)
#   new_supplied: whether the caller gave the new name, i.e. !missing(<new name>)
#   old_value: the value of the argument under its old name
#   old_supplied: whether the caller gave the old name, i.e. !missing(<old name>). Checked rather
#     than is.null(old_value), because NULL can be a meaningful value (e.g. sort_colname = NULL).
#   new_name, old_name: the argument names, for messages
#   function_name: the calling function, for messages
# If the old name was given, warns that it is deprecated (class "deprecatedWarning", as from
# .Deprecated()) and returns its value. Giving both names is an error.
resolve_renamed_argument <- function(new_value, new_supplied, old_value, old_supplied, new_name,
                                     old_name, function_name) {
  if (!old_supplied) return(new_value)

  if (new_supplied) {
    stop(
      function_name, ": `", old_name, "` is the deprecated name of `", new_name, "`; ",
      "give only `", new_name, "`.",
      call. = FALSE)
  }
  warning(structure(
    class = c("deprecatedWarning", "warning", "condition"),
    list(
      message = paste0(
        function_name, ": argument `", old_name, "` is deprecated; use `", new_name, "` instead."),
      call = NULL)))
  old_value
}
