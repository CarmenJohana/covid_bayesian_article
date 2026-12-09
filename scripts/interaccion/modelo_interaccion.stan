// Regresión logística bayesiana con datos agrupados (verosimilitud binomial).
//   k_g ~ Binomial(n_g, pi_g),  logit(pi_g) = b0c + Xc[g] * b
// Xc tiene las columnas CENTRADAS (se resta la media ponderada por casos), así que b0c es el
// log-odds de un caso "promedio". El intercepto sin centrar se recupera en R:
//   b0 = b0c - sum(medias .* b)
data {
  int<lower=1> G;                       // grupos (combinaciones distintas de predictores)
  int<lower=1> P;                       // columnas de la matriz de diseño (sin intercepto)
  array[G] int<lower=0> n;              // casos por grupo
  array[G] int<lower=0> k;              // muertes por grupo
  matrix[G, P] Xc;                      // predictores centrados
  real prior_media_b0c;
  real<lower=0> prior_sd_b0c;
  vector<lower=0>[P] prior_sd;          // sd del prior de cada coeficiente (media 0)
}
parameters {
  real b0c;
  vector[P] b;
}
model {
  b0c ~ normal(prior_media_b0c, prior_sd_b0c);
  b ~ normal(0, prior_sd);
  k ~ binomial_logit_glm(n, Xc, b0c, b);
}
