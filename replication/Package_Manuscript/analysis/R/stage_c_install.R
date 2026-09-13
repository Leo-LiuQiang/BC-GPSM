# Invoke R's own source-package installer with an explicit runtime for children.
# macOS framework shell wrappers can point to a different installed R version.
if (!identical(as.character(getRversion()), "4.4.2")) stop("Installer requires R 4.4.2.")
args <- commandArgs(TRUE)
value <- function(name) substring(args[startsWith(args, paste0(name, "="))][1L], nchar(name) + 2L)
library_path <- normalizePath(value("library"), mustWork = TRUE)
tarball <- normalizePath(value("tarball"), mustWork = TRUE)
installer <- getFromNamespace(".install_packages", "tools")
private <- new.env(parent = environment(installer))
private$R_runR <- function(cmd = NULL, Ropts = "", env = "", stdout = TRUE, stderr = TRUE,
                          stdin = NULL, arch = "", timeout = 0) {
  if (nzchar(arch)) stop("This pinned installation uses the current R architecture only.")
  binary <- file.path(R.home("bin"), "exec", "R")
  if (!file.exists(binary)) binary <- file.path(R.home("bin"), "R")
  suppressWarnings(system2(binary, Ropts, stdout = stdout, stderr = stderr, stdin = stdin,
                           input = cmd, env = c(paste0("R_HOME=", shQuote(R.home())), env), timeout = timeout))
}
environment(installer) <- private
cat("Installer and child runtime:", as.character(getRversion()), R.home(), "\n")
installer(args = c(paste0("--library=", library_path), "--no-multiarch", tarball), no.q = FALSE)
