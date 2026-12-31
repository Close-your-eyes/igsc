test_that("letters_only rejects all nonletters on every sampling pass", {
  skip_if_not_installed("randomNames")
  skip_if_not_installed("brathering")
  calls <- 0L
  testthat::local_mocked_bindings(
    randomNames = function(n, ...) {
      calls <<- calls + 1L
      if (calls == 1L) {
        c("Alice", "Mary Jane", "Anne-Marie", "O'Connor", "Name2",
          "A_B", "A.B", "Leading ", " Trailing", "Newline\n",
          "A\U0001F642", NA_character_, "J\u00fcrgen", "Zo\u00eb")
      } else {
        c("J\u00fcrgen", "\u0141ukasz", "\u00c9lodie", "Any!")
      }
    },
    .package = "randomNames"
  )
  result <- pick_randomNames(4, names_to_avoid = "Alice", letters_only = TRUE)
  expect_equal(result, c("J\u00fcrgen", "Zo\u00eb", "\u0141ukasz", "\u00c9lodie"))
  expect_true(all(grepl("\\A\\p{L}+\\z", result, perl = TRUE)))
  expect_equal(calls, 2L)
})

test_that("letters_only is enabled by default", {
  skip_if_not_installed("randomNames")
  skip_if_not_installed("brathering")
  testthat::local_mocked_bindings(
    randomNames = function(n, ...) c("A_B", "Anna2", "Marie", "J\u00fcrgen"),
    .package = "randomNames"
  )
  expect_equal(pick_randomNames(2), c("Marie", "J\u00fcrgen"))
})

test_that("legacy avoid_chars performs literal matching and permits other symbols", {
  skip_if_not_installed("randomNames")
  skip_if_not_installed("brathering")
  testthat::local_mocked_bindings(
    randomNames = function(n, ...) c("A.B", "A_B", "Anne-Marie", "Mary Jane"),
    .package = "randomNames"
  )
  expect_equal(pick_randomNames(2, avoid_chars = c(".", "_")),
               c("Anne-Marie", "Mary Jane"))
  expect_equal(pick_randomNames(4, letters_only = FALSE),
               c("A.B", "A_B", "Anne-Marie", "Mary Jane"))
})

test_that("incompatible separators and numeric suffixes are rejected", {
  skip_if_not_installed("randomNames")
  skip_if_not_installed("brathering")
  expect_error(pick_randomNames(2, letters_only = NA), "TRUE or FALSE")
  expect_error(pick_randomNames(2, letters_only = TRUE, number_duplicates = TRUE),
               "require letters_only = FALSE")
  expect_error(pick_randomNames(2,
                                randomNames_args = list(which.names = "both",
                                                        name.sep = " ")),
               "name.sep contains non-letter")
  expect_error(pick_randomNames(2, avoid_chars = ".",
                                randomNames_args = list(which.names = "both",
                                                        name.sep = ".")),
               "forbidden avoid_chars")
})

test_that("numeric suffixes are allowed with letters_only disabled", {
  skip_if_not_installed("randomNames")
  skip_if_not_installed("brathering")
  testthat::local_mocked_bindings(
    randomNames = function(n, ...) rep("Anna", n),
    .package = "randomNames"
  )
  expect_equal(pick_randomNames(2, number_duplicates = TRUE,
                                number_duplicates_pad = FALSE,
                                letters_only = FALSE),
               c("Anna", "Anna1"))
})

test_that("actual randomNames samples are unique and letter-only", {
  skip_if_not_installed("randomNames")
  skip_if_not_installed("brathering")
  set.seed(42)
  result <- pick_randomNames(100, letters_only = TRUE)
  expect_length(result, 100)
  expect_false(anyDuplicated(result) > 0L)
  expect_true(all(grepl("\\A\\p{L}+\\z", result, perl = TRUE)))
  full <- pick_randomNames(10, letters_only = FALSE,
                           randomNames_args = list(which.names = "both",
                                                   name.order = "first.last",
                                                   name.sep = " "))
  expect_true(all(grepl(" ", full, fixed = TRUE)))
})
