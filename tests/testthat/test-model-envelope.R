test_that("large relay calls use one literal without changing named calls", {
  testthat::local_mocked_bindings(.vert_request=function(conns,expression)expression,.package="dsVertClient")
  value<-paste(rep("Aa09_-",1000),collapse="")
  for(action in c("row-put-raw","row-share-last")) {
    z<-.vert_model_call(list(),"D","envelope-test",action,number=2L,value=value)
    header<-.vert_token(list(data="D",model="envelope-test",action=action,number=2L))
    expect_identical(z,call("vertModelDS",paste0(sprintf("%08d",nchar(header)),header,value)))
  }
  expect_identical(.vert_model_call(list(),"D","envelope-test","row-get",number=2L,value="small"),
    call("vertModelDS",data="D",model="envelope-test",action="row-get",number=2L,value="small"))
})
