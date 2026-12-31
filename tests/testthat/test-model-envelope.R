test_that("large relay calls use one literal without changing named calls", {
  testthat::local_mocked_bindings(.vert_request=function(conns,expression)expression,.package="dsVertClient")
  value<-paste(rep("Aa09_-",1000),collapse="")
  for(action in c("row-put-raw","row-share-last","chain-put-raw","chain-receive-last")) {
    z<-.vert_model_call(list(),"D","envelope-test",action,number=2L,value=value)
    header<-.vert_token(list(data="D",model="envelope-test",action=action,number=2L))
    expect_identical(z,call("vertModelDS",paste0(sprintf("%08d",nchar(header)),header,value)))
  }
  expect_identical(.vert_model_call(list(),"D","envelope-test","row-get",number=2L,value="small"),
    call("vertModelDS",data="D",model="envelope-test",action="row-get",number=2L,value="small"))
})
test_that("a 960 KiB row envelope crosses the unchanged DSLite parser", {
  skip_if_not_installed("DSLite")
  value<-strrep("Az09_-",163840L)
  local_mocked_bindings(.vert_request=function(conns,expr).vert_call_text(expr),.package="dsVertClient")
  for(action in c("row-put-raw","row-accept-keys-last","row-receive2-last","chain-put-raw","chain-share-last")) {
    text<-.vert_model_call(list(),"D","pass-parser-boundary",action,number=2L,value=value)
    expect_lt(nchar(text,type="bytes"),1e6)
    node<-DSLite:::testParse(text)
    DSLite:::validateNode(node,TRUE)
    decoded<-parse(text=node$to_string())[[1L]][[2L]]
    header_length<-as.integer(substr(decoded,1,8))
    expect_identical(substring(decoded,9L+header_length),value)
  }
})
