test_that("scalar call text preserves exact endpoint arguments", {
  ascii<-vapply(1:127,function(i)rawToChar(as.raw(i)),character(1))
  for(value in c("", "a'\"\\\n\t", "á λ", "token\n", paste0("safe",ascii,"tail"),
                paste(rep("ab-09_",30000),collapse=""))) {
    expr<-call("vertModelDS",data="D",model="model-test",action="put",value=value,number=1L)
    text<-.vert_call_text(expr)
    expect_type(text,"character")
    expect_identical(parse(text=text)[[1]],expr)
  }
  calls<-list(A=call("vertHelloDS",data="D",id="id",session="s"),
              B=call("vertHelloDS",data="E",id="pid",session="s"))
  texts<-.vert_call_text(calls)
  expect_identical(names(texts),names(calls))
  expect_identical(lapply(texts,function(x)parse(text=x)[[1]]),calls)
  expr<-call("f",x=quote(a+b))
  expect_identical(.vert_call_text(expr),expr)
})
