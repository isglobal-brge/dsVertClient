test_that('an unresolved coarse root only proposes a fully evaluated terminal point', {
  points<-numeric();coarse<-TRUE
  evaluate<-function(b) {
    points<<-c(points,b)
    if(coarse&&abs(b-.995)<1e-12) {
      coarse<<-FALSE
      return(list(gradient=-.01,error=c(0,.02),unresolved=TRUE,accurate=FALSE))
    }
    list(gradient=b*b-1,error=c(0,1e-15),accurate=TRUE)
  }
  stop_test<-function(b,z,h)isTRUE(z$accurate)&&abs(z$gradient)<1e-12
  fit<-.vert_bfgs(evaluate,1.1,1,initial_inverse=matrix(.5),slope_only=TRUE,
    stop_test=stop_test,terminal_step=TRUE)
  expect_equal(points,c(1.1,.995,1),tolerance=1e-13)
  expect_equal(fit$coefficients,1,tolerance=1e-13)
  expect_true(fit$evaluation$accurate)
  expect_false(isTRUE(fit$evaluation$unresolved))
})

test_that('a failed terminal proposal refines the original point before searching', {
  points<-numeric();coarse<-TRUE
  evaluate<-function(b) {
    points<<-c(points,b)
    if(coarse) {
      coarse<<-FALSE
      return(list(gradient=.0105,error=c(0,.02),unresolved=TRUE,accurate=FALSE))
    }
    list(gradient=b,error=c(0,1e-16),accurate=TRUE)
  }
  stop_test<-function(b,z,h)isTRUE(z$accurate)&&abs(z$gradient)<1e-12
  fit<-.vert_bfgs(evaluate,.01,1,initial_inverse=matrix(1),slope_only=TRUE,
    stop_test=stop_test,terminal_step=TRUE)
  expect_equal(points[1:3],c(.01,-.0005,.01),tolerance=1e-15)
  expect_equal(fit$coefficients,0,tolerance=1e-15)
  expect_true(fit$converged)
  expect_error(.vert_bfgs(evaluate,.01,1,terminal_step=TRUE),'certificate stopping test')
  points<-numeric();coarse<-TRUE
  bounded<-.vert_bfgs(evaluate,.01,1,initial_inverse=matrix(1),slope_only=TRUE,
    stop_test=stop_test,terminal_step=TRUE,terminal_radius=1e-4)
  expect_equal(points[1:2],c(.01,.01),tolerance=1e-15)
  expect_equal(bounded$coefficients,0,tolerance=1e-15)
})
