# Draw to a null device so the tests do not leave an Rplots.pdf behind.
grDevices::pdf(NULL)
withr::defer(grDevices::dev.off(), teardown_env())
