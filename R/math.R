logit <- function(x, eps=1e-9) {
	log(x + eps) - log(1 - x + eps)
}

logistic <- function(x) {
	1 / (1 + exp(-x))
}

mirror <- function(b, cut=0.5) {
	ifelse(b < cut, b, 1 - b)
}

threshold <- function(xs, prob=0.5) {
	q <- quantile(xs, prob=prob);
	xs[xs < q] <- q;
	xs
}

log_sum_exp <- function(x) {
	x.max <- max(x);
	log(sum(exp(x - x.max))) + x.max
}

