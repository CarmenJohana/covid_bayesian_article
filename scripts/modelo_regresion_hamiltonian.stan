// Regresión logística bayesiana con fases de vacunación (datos agrupados).
// Mismo modelo que modelo_regresion_fases.R; aquí el posterior se muestrea con HMC (NUTS).
//
//   k_g | theta ~ Binomial(n_g, pi_g)
//   logit(pi_g) = b0c + Xc_g * b_num + Z[comb_g] * b_cat
//
//   Xc   : predictores numéricos centrados (edad_10, sexom, meses)
//   Z    : una fila por combinación de niveles (departamento, etnia, etapa) con las
//          indicadoras de cada nivel no-referencia, centradas (1{nivel} - proporción media).
//          Así b0c es el log-odds de un caso "promedio", igual que en el script original.
//   comb : combinación de niveles de cada grupo
//
//   theta = (b0c, b_num, b_cat) ~ N(prior_media, prior_sd^2), independientes.
//
// La verosimilitud se reparte entre hilos con reduce_sum y usa binomial_logit_glm, que
// calcula el gradiente de forma analítica (mucho más rápido que construir eta a mano).
functions {
  real suma_parcial_lpmf(array[] int k_trozo, int inicio, int fin,
                    array[] int n, matrix Xc, array[] int comb,
                    vector efecto_comb, vector b_num) {
    return binomial_logit_glm_lupmf(k_trozo | n[inicio:fin], Xc[inicio:fin],
                                    efecto_comb[comb[inicio:fin]], b_num);
  }
}
data {
  int<lower=1> G;                       // grupos (combinaciones únicas de predictores)
  int<lower=1> P;                       // predictores numéricos
  int<lower=0> K;                       // coeficientes de las categóricas (niveles no-referencia)
  int<lower=1> C;                       // combinaciones de niveles de las categóricas
  array[G] int<lower=0> n;              // casos por grupo
  array[G] int<lower=0> k;              // muertes por grupo
  matrix[G, P] Xc;                      // numéricos centrados
  array[G] int<lower=1, upper=C> comb;  // combinación de cada grupo
  matrix[C, K] Z;                       // indicadoras centradas de cada combinación
  vector[1 + P + K] prior_media;
  vector<lower=0>[1 + P + K] prior_sd;
  int<lower=1> grano;                   // tamaño de trozo para reduce_sum
}
parameters {
  vector[1 + P + K] theta;              // (intercepto_c, numéricos, categóricas)
}
model {
  real b0c = theta[1];
  vector[P] b_num = theta[2:(1 + P)];
  vector[K] b_cat = theta[(2 + P):(1 + P + K)];
  vector[C] efecto_comb = b0c + Z * b_cat;

  theta ~ normal(prior_media, prior_sd);
  target += reduce_sum(suma_parcial_lupmf, k, grano, n, Xc, comb, efecto_comb, b_num);
}
