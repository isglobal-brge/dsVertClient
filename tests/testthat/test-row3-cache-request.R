test_that('IPW continuation ignores only the nested formula environment', {
  e<-new.env(parent=baseenv());sys.source(test_path('..','row3-request.R'),e)
  request<-function(env)list(dataset='data-1',implementation='build-1',
    request=list(formula='y ~ t + x',ipw=list(formula=as.formula('t ~ x + z',env=env),
      coefficients=c(0,.1,.2),radius=1e-12,estimand='ATE')))
  a<-request(new.env());b<-request(new.env())
  expect_false(identical(a,b));expect_identical(e$row3_request(a),e$row3_request(b))
  expect_s3_class(a$request$ipw$formula,'formula')
  changed<-b;changed$dataset<-'data-2';expect_false(identical(e$row3_request(a),e$row3_request(changed)))
  changed<-b;changed$implementation<-'build-2';expect_false(identical(e$row3_request(a),e$row3_request(changed)))
  changed<-b;changed$request$ipw$formula<-t~x;expect_false(identical(e$row3_request(a),e$row3_request(changed)))
  changed<-b;changed$request$ipw$coefficients[1]<-1e-15;expect_false(identical(e$row3_request(a),e$row3_request(changed)))
  changed<-b;changed$request$ipw$radius<-2e-12;expect_false(identical(e$row3_request(a),e$row3_request(changed)))
  changed<-b;changed$request$ipw$estimand<-'ATT';expect_false(identical(e$row3_request(a),e$row3_request(changed)))
})
