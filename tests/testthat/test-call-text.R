test_that("scalar call text preserves exact endpoint arguments", {
  ascii<-vapply(1:127,function(i)rawToChar(as.raw(i)),character(1))
  for(value in c("", "a'\"\\\n\t", "á λ", "token\n", "a/b", "a b", "D.x$y;z:1,+-",
                paste0("safe",ascii,"tail"), paste(rep("ab-09_",30000),collapse=""))) {
    expr<-call("vertModelDS",data="D",model="model-test",action="put",value=value,number=1L)
    text<-.vert_call_text(expr)
    expect_type(text,"character")
    expect_null(.dsvert_opal_refusal(text),info=value)
    expect_identical(.dsvert_test_received_arguments(text),as.list(expr)[-1L],info=value)
  }
  # Opal-safe strings, numbers and logicals stay plain literals.
  expr<-call("vertModelDS",data="DA2",model="model-test",action="row-put-raw",
             number=-12L,value="D.x$y;z:1,+-",flag=TRUE,missing=NA,count=NA_integer_)
  text<-.vert_call_text(expr)
  expect_null(.dsvert_opal_refusal(text))
  expect_false(grepl("dsvertLiteralDS",text,fixed=TRUE))
  expect_identical(.dsvert_test_received_arguments(text),as.list(expr)[-1L])
  calls<-list(A=call("vertHelloDS",data="D",id="id",session="s"),
              B=call("vertHelloDS",data="E",id="pid",session="s"))
  texts<-.vert_call_text(calls)
  expect_identical(names(texts),names(calls))
  expect_identical(lapply(texts,function(x)parse(text=x)[[1]]),calls)
  expr<-call("f",x=quote(a+b))
  expect_identical(.vert_call_text(expr),expr)
})

test_that("zero-length, longer and named vectors travel as encoded literals", {
  for(value in list(character(0),integer(0),numeric(0),logical(0),c("a",""),
                    c(a="x"),c(-Inf,27,Inf,NaN,NA),1:3)) {
    expr<-call("vertModelDS",data="D",model="model-test",action="put",value=value)
    text<-.vert_call_text(expr)
    expect_null(.dsvert_opal_refusal(text),info=deparse(value))
    expect_identical(.dsvert_test_received_arguments(text)$value,value,info=deparse(value))
  }
})
