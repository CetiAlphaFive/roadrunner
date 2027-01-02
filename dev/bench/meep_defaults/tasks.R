## Tasks for the meep() default-learner study: seven simulated surfaces with a known mean, and
## 35 real outcomes from CRAN packages (AER, kernlab, MASS, mlbench, modeldata).
sims <- list(
  friedman = function(n){p<-10;X<-matrix(runif(n*p),n);f<-10*sin(pi*X[,1]*X[,2])+20*(X[,3]-.5)^2+10*X[,4]+5*X[,5];list(X=X,f=f)},
  sparse_lin = function(n){p<-50;X<-matrix(rnorm(n*p),n);list(X=X,f=drop(X[,1:5]%*%c(2,-1.5,1,1,-.5)))},
  dense_lin = function(n){p<-40;S<-.5^abs(outer(1:p,1:p,"-"));X<-matrix(rnorm(n*p),n)%*%chol(S);list(X=X,f=drop(X%*%(rep(c(1,-1),p/2)*.4)))},
  additive = function(n){p<-10;X<-matrix(runif(n*p,-2,2),n);list(X=X,f=sin(2*X[,1])+X[,2]^2-1.5*abs(X[,3])+exp(X[,4]/2))},
  steps = function(n){p<-10;X<-matrix(rnorm(n*p),n);list(X=X,f=2*(X[,1]>0)*(X[,2]>0)-1.5*(X[,3]>.5)+1*(X[,4]< -.5)*(X[,1]<0))},
  kang_schafer = function(n){Z<-matrix(rnorm(n*4),n);X<-cbind(exp(Z[,1]/2),Z[,2]/(1+exp(Z[,1]))+10,(Z[,1]*Z[,3]/25+.6)^3,(Z[,2]+Z[,4]+20)^2);list(X=X,f=drop(Z%*%c(27.4,13.7,13.7,13.7)))},
  mixed_types = function(n){X<-matrix(rnorm(n*6),n);g<-factor(sample(letters[1:8],n,TRUE));b<-rbinom(n,1,.4);e<-c(-1,1,.5,0,-.5,1.5,-1.5,.2)
    list(X=data.frame(X,g=g,b=b),f=X[,1]+e[g]+b*X[,2]+.5*X[,3]^2)})
mk_sim <- function(nm,fam,n,seed){set.seed(seed);d<-sims[[nm]](n+4000);f<-drop(scale(d$f));tr<-seq_len(n)
  if(fam=="gaussian"){m<-f;y<-f+rnorm(length(f),sd=1)}else{m<-plogis(1.3*f);y<-rbinom(length(f),1,m)}
  list(X=d$X[tr,,drop=FALSE],y=y[tr],Xt=d$X[-tr,,drop=FALSE],yt=y[-tr],mt=m[-tr])}
g <- function(pk,nm){e<-new.env();suppressWarnings(data(list=nm,package=pk,envir=e));as.data.frame(get(nm,e))}
real <- list(
 boston=list("MASS","Boston","medv"), concrete=list("modeldata","concrete","compressive_strength"),
 ames=list("modeldata","ames","Sale_Price",log=TRUE,drop=character()), chicago=list("modeldata","Chicago","ridership",drop="date"),
 cps85=list("AER","CPS1985","wage",log=TRUE), cps88=list("AER","CPS1988","wage",log=TRUE),
 houseprices=list("AER","HousePrices","price",log=TRUE), caschools=list("AER","CASchools","math",drop=c("district","school","read")),
 psidwage=list("AER","PSID7682","wage",log=TRUE,drop="id"), profs=list("AER","TeachingRatings","eval",drop="prof"),
 ozone=list("mlbench","Ozone","V4"), crickets=list("MASS","UScereal","calories",drop="x"),
 cars93=list("MASS","Cars93","Price",drop=c("Min.Price","Max.Price","Manufacturer","Model","Make")),
 credits=list("AER","CreditCard","expenditure",drop=c("card","share")), nmes=list("AER","NMES1988","visits"),
 stackoverflow=list("modeldata","stackoverflow","Salary",drop="Country"),
 pima=list("mlbench","PimaIndiansDiabetes2","diabetes"), sonar=list("mlbench","Sonar","Class"),
 iono=list("mlbench","Ionosphere","Class",drop="V2"), breast=list("mlbench","BreastCancer","Class",drop="Id"),
 spam=list("kernlab","spam","type"), churn=list("modeldata","mlc_churn","churn"), attrition=list("modeldata","attrition","Attrition"),
 credit=list("modeldata","credit_data","Status"), union=list("AER","PSID7682","union",drop="id"), card=list("AER","CreditCard","card",drop=c("share","expenditure")),
 cpsunion=list("AER","CPS1985","union"), cpsparttime=list("AER","CPS1988","parttime"), insurance=list("AER","HealthInsurance","insurance"),
 medicaid=list("AER","NMES1988","insurance"), affairs=list("AER","Affairs","affairs",bin=TRUE),
 swisslabor=list("AER","SwissLabor","participation"), votes=list("mlbench","HouseVotes84","Class"),
 cells=list("modeldata","cells","class",drop="case"), resume=list("AER","ResumeNames","call",drop="name"))
mk_real <- function(nm,seed,cap=1500){r<-real[[nm]];d<-g(r[[1]],r[[2]]);y<-d[[r[[3]]]];d<-d[setdiff(names(d),c(r[[3]],r$drop))]
  for(v in names(d)) if(is.character(d[[v]])) d[[v]]<-factor(d[[v]])
  for(v in names(d)) if(is.ordered(d[[v]])) d[[v]]<-factor(as.character(d[[v]]))
  if(!is.null(r$bin)) y<-as.integer(y>0); if(!is.null(r$log)) y<-log(y)
  fam<-if(is.factor(y)||length(unique(y))==2)"binomial" else "gaussian"; if(fam=="binomial") y<-as.integer(factor(y))-1L
  ok<-!is.na(y);d<-d[ok,,drop=FALSE];y<-as.numeric(y[ok]);set.seed(seed);i<-sample(length(y));nt<-min(cap,floor(.7*length(y)));tr<-i[seq_len(nt)];te<-i[-seq_len(nt)];te<-te[seq_len(min(4000,length(te)))]
  d<-droplevels(d[c(tr,te),,drop=FALSE]);a<-seq_along(tr)
  list(X=d[a,,drop=FALSE],y=y[tr],Xt=d[-a,,drop=FALSE],yt=y[te],mt=NULL,fam=fam)}
