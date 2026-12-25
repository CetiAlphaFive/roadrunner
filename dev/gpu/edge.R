HERE <- "."; source("gpu.R")

set.seed(1); mk<-function(n,p=20){x<-matrix(runif(n*p),n);list(x=x,y=10*x[,1]*x[,2]+x[,3]+rnorm(n,sd=.3))}
d<-mk(3000); te<-mk(2000)
a<-gpu_pred(gpu_forest(d$x,d$y,30),te$x)
cat("repeat identical", identical(a,gpu_pred(gpu_forest(d$x,d$y,30),te$x)), "\n")
cat("batching identical", identical(a,gpu_pred(gpu_forest(d$x,d$y,30,entries=21000),te$x)), "\n")
cat("hist chunks identical", identical(a,gpu_pred(gpu_forest(d$x,d$y,30,hist=50000),te$x)), "\n")
for(n in c(2,10,200,256,257,600)){e<-mk(n);g<-gpu_forest(e$x,e$y,50);cat(n,"mse",mean((gpu_pred(g,te$x)-te$y)^2),"nodes",gpu_nodes(g),"\n")}
e<-mk(1000);e$x[,1]<-round(e$x[,1]*3);e$x[,5]<-0;g<-gpu_forest(e$x,e$y,50);cat("ties/constant ok",gpu_nodes(g),"\n")
g<-gpu_forest(d$x,d$y*0+1,5);cat("constant y",gpu_nodes(g),range(gpu_pred(g,te$x)),"\n")
g<-gpu_forest(d$x,d$y,1,mtry=20,min.node=1);p<-gpu_pred(g,d$x);cat("one deep tree: exact on in-bag rows", mean(abs(p-d$y)<1e-5),"(expect ~.632)\n")
g<-gpu_forest(mk(1000,150)$x,rnorm(1000),5);cat("p=150 ok\n")
