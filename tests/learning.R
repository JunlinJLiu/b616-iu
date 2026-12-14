library(b616)
set.seed(616)
X <- matrix(rnorm(60),20,3)
p <- pca_fit(X)
d <- p$diagnostics
ref <- prcomp(X)
stopifnot(max(abs(sweep(p$estimate %*% t(d$loadings),2,d$center,"+")-X))<1e-12,
          max(abs(d$explained-ref$sdev^2/sum(ref$sdev^2)))<1e-12)
D <- as.matrix(dist(X))
m <- classical_mds(D,3)
stopifnot(max(abs(as.matrix(dist(m$estimate))-D))<1e-9)
for (s in c("average","single","complete"))
  stopifnot(max(abs(agglomerate(D,s)$height-hclust(dist(X),s)$height))<1e-12)
centers <- X[c(1,12),]
k <- kmeans_fit(X,centers)
ref <- kmeans(X,centers,algorithm="Lloyd")
stopifnot(k$status=="converged", all(k$estimate==ref$cluster),
          abs(k$diagnostics$withinss-ref$tot.withinss)<1e-10,
          length(unique(kmeans_fit(X,X[c(1,1),])$estimate))==2)
v <- svm_linear(matrix(c(-2,-1,1,2)), c(-1,-1,1,1))
stopifnot(v$status=="converged",abs(v$estimate-1)<1e-6,
          inherits(try(svm_linear(X,rep(1,20)),silent=TRUE),"try-error"),
          inherits(try(kmeans_fit(X,22),silent=TRUE),"try-error"),
          inherits(try(pca_fit(X*0),silent=TRUE),"try-error"))
