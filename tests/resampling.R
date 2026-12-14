library(b616)
x <- c(1,3,7,10,22)
set.seed(616)
ref <- replicate(150, mean(x[sample.int(5,5,TRUE)]))
set.seed(616)
r <- bootstrap(x,B=150)
b <- bootstrap(x,B=300,interval="bca")
j <- jackknife(x)
stopifnot(identical(r$diagnostics$replicates,ref), abs(r$diagnostics$se-sd(ref))<1e-12,
          max(abs(r$diagnostics$interval-quantile(ref,c(.025,.975))))<1e-10,
          b$n_eval==306, diff(b$diagnostics$interval)>0,
          abs(j$diagnostics$se-sd(x)/sqrt(5))<1e-12,
          abs(j$diagnostics$bias)<1e-12, j$n_eval==6,
          bootstrap(x,B=4,simulate=identity,interval="basic")$diagnostics$se==0,
          inherits(try(bootstrap(1:3,B=1),silent=TRUE),"try-error"),
          inherits(try(jackknife(1),silent=TRUE),"try-error"))
a <- lcg_uniform(3)
stopifnot(a$state==1622650073,lcg_uniform(1,a$state)$state==lcg_uniform(4)$state,
          abs(inverse_sample(1,function(u) -log1p(-u),function(n) .5)-log(2))<1e-12)
s <- rejection_sample(5000,runif,log)
bad <- rejection_sample(5,runif,function(x) rep(-Inf,length(x)),max_draws=10)
stopifnot(abs(mean(s$estimate)-2/3)<.02,abs(s$diagnostics$rate-.5)<.03,
          bad$n_eval==10,bad$status=="max_draws",length(bad$estimate)==0,
          inherits(try(rejection_sample(2,runif,identity),silent=TRUE),"try-error"),
          antithetic_mc(identity,50)$diagnostics$mc_se==0,
          control_mc(2*x+1,x,3)$estimate==7,
          all(importance_resample(1:3,c(-Inf,0,-Inf))$estimate==2))
