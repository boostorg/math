// TypeScript bindings for emscripten-generated code.  Automatically generated at compile time.
declare var RuntimeExports: {
    stackSave: () => any;
    /** @type {!Uint8Array} */
    HEAPU8: Uint8Array;
};
interface WasmModule {
}

export interface ClassHandle {
  isAliasOf(other: ClassHandle): boolean;
  delete(): void;
  deleteLater(): this;
  isDeleted(): boolean;
  // @ts-ignore - If targeting lower than ESNext, this symbol might not exist.
  [Symbol.dispose](): void;
  clone(): this;
}
export interface normal_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface students_t_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface chi_squared_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface beta_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface gamma_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface exponential_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface lognormal_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface weibull_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface cauchy_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface fisher_f_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface uniform_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface laplace_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface logistic_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface non_central_chi_squared_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface non_central_t_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface binomial_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface poisson_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface negative_binomial_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface geometric_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface arcsine_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface bernoulli_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface extreme_value_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface generalized_extreme_value_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface holtsmark_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface hypergeometric_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface inverse_chi_squared_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface inverse_gamma_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface inverse_gaussian_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface kolmogorov_smirnov_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface landau_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface mapairy_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface non_central_beta_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface non_central_f_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface pareto_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface rayleigh_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface saspoint5_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface skew_normal_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface triangular_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface von_mises_distribution extends ClassHandle {
  pdf(_0: number): number;
  pdf_array(_0: any): any;
  cdf(_0: number): number;
  cdf_array(_0: any): any;
  ccdf(_0: number): number;
  ccdf_array(_0: any): any;
  quantile(_0: number): number;
  quantile_array(_0: any): any;
  mean(): number;
  variance(): number;
  entropy(): number;
  support(): any;
}

export interface fft extends ClassHandle {
  transform(_0: any): any;
  inverse_transform(_0: any): any;
}

export interface real_fft extends ClassHandle {
  transform(_0: any): any;
}

export interface nsga2_optimizer extends ClassHandle {
  ask(): any;
  tell(_0: any): void;
  front(): any;
  population(): any;
  objectives(): any;
  ranks(): any;
}

export interface qlognehvi_optimizer extends ClassHandle {
  ask(): any;
  ask(_0: number): any;
  tell(_0: any): void;
  front(): any;
  points(): any;
  objectives(): any;
  reference_point(): any;
}

export interface gradient_optimizer extends ClassHandle {
  step(): void;
  steps(_0: number): any;
  arguments(): any;
  gradients(): any;
  objective_value(): number;
  radius(): number;
  function_calls(): number;
  hessian_vector_products(): number;
}

interface EmbindModule {
  tgamma(_0: number): number;
  tgamma_array(_0: any): any;
  tgamma(_0: number, _1: number): number;
  tgamma_array(_0: number, _1: any): any;
  lgamma(_0: number): number;
  lgamma_array(_0: any): any;
  digamma(_0: number): number;
  digamma_array(_0: any): any;
  trigamma(_0: number): number;
  trigamma_array(_0: any): any;
  polygamma(_0: number, _1: number): number;
  polygamma_array(_0: number, _1: any): any;
  tgamma1pm1(_0: number): number;
  tgamma1pm1_array(_0: any): any;
  tgamma_lower(_0: number, _1: number): number;
  tgamma_lower_array(_0: number, _1: any): any;
  tgamma_ratio(_0: number, _1: number): number;
  tgamma_ratio_array(_0: number, _1: any): any;
  tgamma_delta_ratio(_0: number, _1: number): number;
  tgamma_delta_ratio_array(_0: number, _1: any): any;
  gamma_p(_0: number, _1: number): number;
  gamma_p_array(_0: number, _1: any): any;
  gamma_q(_0: number, _1: number): number;
  gamma_q_array(_0: number, _1: any): any;
  gamma_p_inv(_0: number, _1: number): number;
  gamma_p_inv_array(_0: number, _1: any): any;
  gamma_q_inv(_0: number, _1: number): number;
  gamma_q_inv_array(_0: number, _1: any): any;
  gamma_p_derivative(_0: number, _1: number): number;
  gamma_p_derivative_array(_0: number, _1: any): any;
  beta(_0: number, _1: number): number;
  beta_array(_0: number, _1: any): any;
  beta(_0: number, _1: number, _2: number): number;
  beta_array(_0: number, _1: number, _2: any): any;
  betac(_0: number, _1: number, _2: number): number;
  betac_array(_0: number, _1: number, _2: any): any;
  ibeta(_0: number, _1: number, _2: number): number;
  ibeta_array(_0: number, _1: number, _2: any): any;
  ibetac(_0: number, _1: number, _2: number): number;
  ibetac_array(_0: number, _1: number, _2: any): any;
  ibeta_inv(_0: number, _1: number, _2: number): number;
  ibeta_inv_array(_0: number, _1: number, _2: any): any;
  ibetac_inv(_0: number, _1: number, _2: number): number;
  ibetac_inv_array(_0: number, _1: number, _2: any): any;
  ibeta_derivative(_0: number, _1: number, _2: number): number;
  ibeta_derivative_array(_0: number, _1: number, _2: any): any;
  erf(_0: number): number;
  erf_array(_0: any): any;
  erfc(_0: number): number;
  erfc_array(_0: any): any;
  erf_inv(_0: number): number;
  erf_inv_array(_0: any): any;
  erfc_inv(_0: number): number;
  erfc_inv_array(_0: any): any;
  expint(_0: number): number;
  expint_array(_0: any): any;
  expint(_0: number, _1: number): number;
  expint_array(_0: number, _1: any): any;
  zeta(_0: number): number;
  zeta_array(_0: any): any;
  cyl_bessel_j(_0: number, _1: number): number;
  cyl_bessel_j_array(_0: number, _1: any): any;
  cyl_neumann(_0: number, _1: number): number;
  cyl_neumann_array(_0: number, _1: any): any;
  cyl_bessel_i(_0: number, _1: number): number;
  cyl_bessel_i_array(_0: number, _1: any): any;
  cyl_bessel_k(_0: number, _1: number): number;
  cyl_bessel_k_array(_0: number, _1: any): any;
  sph_bessel(_0: number, _1: number): number;
  sph_bessel_array(_0: number, _1: any): any;
  sph_neumann(_0: number, _1: number): number;
  sph_neumann_array(_0: number, _1: any): any;
  airy_ai(_0: number): number;
  airy_ai_array(_0: any): any;
  airy_bi(_0: number): number;
  airy_bi_array(_0: any): any;
  airy_ai_prime(_0: number): number;
  airy_ai_prime_array(_0: any): any;
  airy_bi_prime(_0: number): number;
  airy_bi_prime_array(_0: any): any;
  ellint_1(_0: number): number;
  ellint_1_array(_0: any): any;
  ellint_1(_0: number, _1: number): number;
  ellint_1_array(_0: number, _1: any): any;
  ellint_2(_0: number): number;
  ellint_2_array(_0: any): any;
  ellint_2(_0: number, _1: number): number;
  ellint_2_array(_0: number, _1: any): any;
  ellint_3(_0: number, _1: number): number;
  ellint_3_array(_0: number, _1: any): any;
  ellint_3(_0: number, _1: number, _2: number): number;
  ellint_3_array(_0: number, _1: number, _2: any): any;
  lambert_w0(_0: number): number;
  lambert_w0_array(_0: any): any;
  lambert_wm1(_0: number): number;
  lambert_wm1_array(_0: any): any;
  owens_t(_0: number, _1: number): number;
  owens_t_array(_0: number, _1: any): any;
  legendre_p(_0: number, _1: number): number;
  legendre_p_array(_0: number, _1: any): any;
  laguerre(_0: number, _1: number): number;
  laguerre_array(_0: number, _1: any): any;
  hermite(_0: number, _1: number): number;
  hermite_array(_0: number, _1: any): any;
  chebyshev_t(_0: number, _1: number): number;
  chebyshev_t_array(_0: number, _1: any): any;
  log1p(_0: number): number;
  log1p_array(_0: any): any;
  expm1(_0: number): number;
  expm1_array(_0: any): any;
  cbrt(_0: number): number;
  cbrt_array(_0: any): any;
  sqrt1pm1(_0: number): number;
  sqrt1pm1_array(_0: any): any;
  powm1(_0: number, _1: number): number;
  powm1_array(_0: number, _1: any): any;
  sinc_pi(_0: number): number;
  sinc_pi_array(_0: any): any;
  sin_pi(_0: number): number;
  sin_pi_array(_0: any): any;
  cos_pi(_0: number): number;
  cos_pi_array(_0: any): any;
  hypergeometric_0F1(_0: number, _1: number): number;
  hypergeometric_0F1_array(_0: number, _1: any): any;
  hypergeometric_1F1(_0: number, _1: number, _2: number): number;
  hypergeometric_1F1_array(_0: number, _1: number, _2: any): any;
  hypergeometric_2F0(_0: number, _1: number, _2: number): number;
  hypergeometric_2F0_array(_0: number, _1: number, _2: any): any;
  jacobi_sn(_0: number, _1: number): number;
  jacobi_sn_array(_0: number, _1: any): any;
  jacobi_cn(_0: number, _1: number): number;
  jacobi_cn_array(_0: number, _1: any): any;
  jacobi_dn(_0: number, _1: number): number;
  jacobi_dn_array(_0: number, _1: any): any;
  jacobi_zeta(_0: number, _1: number): number;
  jacobi_zeta_array(_0: number, _1: any): any;
  heuman_lambda(_0: number, _1: number): number;
  heuman_lambda_array(_0: number, _1: any): any;
  ellint_d(_0: number): number;
  ellint_d_array(_0: any): any;
  ellint_d(_0: number, _1: number): number;
  ellint_d_array(_0: number, _1: any): any;
  jacobi_theta1(_0: number, _1: number): number;
  jacobi_theta1_array(_0: number, _1: any): any;
  jacobi_theta2(_0: number, _1: number): number;
  jacobi_theta2_array(_0: number, _1: any): any;
  jacobi_theta3(_0: number, _1: number): number;
  jacobi_theta3_array(_0: number, _1: any): any;
  jacobi_theta4(_0: number, _1: number): number;
  jacobi_theta4_array(_0: number, _1: any): any;
  prolate_spheroidal_eigenvalue(_0: number, _1: number, _2: number): number;
  prolate_spheroidal_eigenvalue_array(_0: number, _1: number, _2: any): any;
  oblate_spheroidal_eigenvalue(_0: number, _1: number, _2: number): number;
  oblate_spheroidal_eigenvalue_array(_0: number, _1: number, _2: any): any;
  prolate_spheroidal_angular(_0: number, _1: number, _2: number, _3: number): number;
  prolate_spheroidal_angular_prime(_0: number, _1: number, _2: number, _3: number): number;
  prolate_spheroidal_angular_array(_0: number, _1: number, _2: number, _3: any): any;
  prolate_spheroidal_angular_prime_array(_0: number, _1: number, _2: number, _3: any): any;
  oblate_spheroidal_angular(_0: number, _1: number, _2: number, _3: number): number;
  oblate_spheroidal_angular_prime(_0: number, _1: number, _2: number, _3: number): number;
  oblate_spheroidal_angular_array(_0: number, _1: number, _2: number, _3: any): any;
  oblate_spheroidal_angular_prime_array(_0: number, _1: number, _2: number, _3: any): any;
  prolate_spheroidal_radial_1(_0: number, _1: number, _2: number, _3: number): number;
  prolate_spheroidal_radial_1_prime(_0: number, _1: number, _2: number, _3: number): number;
  prolate_spheroidal_radial_1_array(_0: number, _1: number, _2: number, _3: any): any;
  prolate_spheroidal_radial_1_prime_array(_0: number, _1: number, _2: number, _3: any): any;
  prolate_spheroidal_radial_2(_0: number, _1: number, _2: number, _3: number): number;
  prolate_spheroidal_radial_2_prime(_0: number, _1: number, _2: number, _3: number): number;
  prolate_spheroidal_radial_2_array(_0: number, _1: number, _2: number, _3: any): any;
  prolate_spheroidal_radial_2_prime_array(_0: number, _1: number, _2: number, _3: any): any;
  oblate_spheroidal_radial_1(_0: number, _1: number, _2: number, _3: number): number;
  oblate_spheroidal_radial_1_prime(_0: number, _1: number, _2: number, _3: number): number;
  oblate_spheroidal_radial_1_array(_0: number, _1: number, _2: number, _3: any): any;
  oblate_spheroidal_radial_1_prime_array(_0: number, _1: number, _2: number, _3: any): any;
  oblate_spheroidal_radial_2(_0: number, _1: number, _2: number, _3: number): number;
  oblate_spheroidal_radial_2_prime(_0: number, _1: number, _2: number, _3: number): number;
  oblate_spheroidal_radial_2_array(_0: number, _1: number, _2: number, _3: any): any;
  oblate_spheroidal_radial_2_prime_array(_0: number, _1: number, _2: number, _3: any): any;
  struve_h(_0: number, _1: number): number;
  struve_h_array(_0: number, _1: any): any;
  struve_h_prime(_0: number, _1: number): number;
  struve_h_prime_array(_0: number, _1: any): any;
  struve_l(_0: number, _1: number): number;
  struve_l_array(_0: number, _1: any): any;
  struve_l_prime(_0: number, _1: number): number;
  struve_l_prime_array(_0: number, _1: any): any;
  fresnel_c(_0: number): number;
  fresnel_c_array(_0: any): any;
  fresnel_s(_0: number): number;
  fresnel_s_array(_0: any): any;
  fresnel_cis(_0: number): any;
  fresnel_cis_array(_0: any): any;
  ellint_rf(_0: number, _1: number, _2: number): number;
  ellint_rf_array(_0: number, _1: number, _2: any): any;
  ellint_rd(_0: number, _1: number, _2: number): number;
  ellint_rd_array(_0: number, _1: number, _2: any): any;
  ellint_rc(_0: number, _1: number): number;
  ellint_rc_array(_0: number, _1: any): any;
  ellint_rg(_0: number, _1: number, _2: number): number;
  ellint_rg_array(_0: number, _1: number, _2: any): any;
  cyl_bessel_j_prime(_0: number, _1: number): number;
  cyl_bessel_j_prime_array(_0: number, _1: any): any;
  cyl_neumann_prime(_0: number, _1: number): number;
  cyl_neumann_prime_array(_0: number, _1: any): any;
  cyl_bessel_i_prime(_0: number, _1: number): number;
  cyl_bessel_i_prime_array(_0: number, _1: any): any;
  cyl_bessel_k_prime(_0: number, _1: number): number;
  cyl_bessel_k_prime_array(_0: number, _1: any): any;
  cyl_bessel_j_zero(_0: number, _1: number): number;
  cyl_neumann_zero(_0: number, _1: number): number;
  airy_ai_zero(_0: number): number;
  airy_bi_zero(_0: number): number;
  gegenbauer(_0: number, _1: number, _2: number): number;
  spherical_harmonic_r(_0: number, _1: number, _2: number, _3: number): number;
  spherical_harmonic_i(_0: number, _1: number, _2: number, _3: number): number;
  normal_distribution: {
    new(_0: number, _1: number): normal_distribution;
  };
  students_t_distribution: {
    new(_0: number): students_t_distribution;
  };
  chi_squared_distribution: {
    new(_0: number): chi_squared_distribution;
  };
  beta_distribution: {
    new(_0: number, _1: number): beta_distribution;
  };
  gamma_distribution: {
    new(_0: number, _1: number): gamma_distribution;
  };
  exponential_distribution: {
    new(_0: number): exponential_distribution;
  };
  lognormal_distribution: {
    new(_0: number, _1: number): lognormal_distribution;
  };
  weibull_distribution: {
    new(_0: number, _1: number): weibull_distribution;
  };
  cauchy_distribution: {
    new(_0: number, _1: number): cauchy_distribution;
  };
  fisher_f_distribution: {
    new(_0: number, _1: number): fisher_f_distribution;
  };
  uniform_distribution: {
    new(_0: number, _1: number): uniform_distribution;
  };
  laplace_distribution: {
    new(_0: number, _1: number): laplace_distribution;
  };
  logistic_distribution: {
    new(_0: number, _1: number): logistic_distribution;
  };
  non_central_chi_squared_distribution: {
    new(_0: number, _1: number): non_central_chi_squared_distribution;
  };
  non_central_t_distribution: {
    new(_0: number, _1: number): non_central_t_distribution;
  };
  binomial_distribution: {
    new(_0: number, _1: number): binomial_distribution;
  };
  poisson_distribution: {
    new(_0: number): poisson_distribution;
  };
  negative_binomial_distribution: {
    new(_0: number, _1: number): negative_binomial_distribution;
  };
  geometric_distribution: {
    new(_0: number): geometric_distribution;
  };
  arcsine_distribution: {
    new(_0: number, _1: number): arcsine_distribution;
  };
  bernoulli_distribution: {
    new(_0: number): bernoulli_distribution;
  };
  extreme_value_distribution: {
    new(_0: number, _1: number): extreme_value_distribution;
  };
  generalized_extreme_value_distribution: {
    new(_0: number, _1: number, _2: number): generalized_extreme_value_distribution;
  };
  holtsmark_distribution: {
    new(_0: number, _1: number): holtsmark_distribution;
  };
  hypergeometric_distribution: {
    new(_0: number, _1: number, _2: number): hypergeometric_distribution;
  };
  inverse_chi_squared_distribution: {
    new(_0: number, _1: number): inverse_chi_squared_distribution;
  };
  inverse_gamma_distribution: {
    new(_0: number, _1: number): inverse_gamma_distribution;
  };
  inverse_gaussian_distribution: {
    new(_0: number, _1: number): inverse_gaussian_distribution;
  };
  kolmogorov_smirnov_distribution: {
    new(_0: number): kolmogorov_smirnov_distribution;
  };
  landau_distribution: {
    new(_0: number, _1: number): landau_distribution;
  };
  mapairy_distribution: {
    new(_0: number, _1: number): mapairy_distribution;
  };
  non_central_beta_distribution: {
    new(_0: number, _1: number, _2: number): non_central_beta_distribution;
  };
  non_central_f_distribution: {
    new(_0: number, _1: number, _2: number): non_central_f_distribution;
  };
  pareto_distribution: {
    new(_0: number, _1: number): pareto_distribution;
  };
  rayleigh_distribution: {
    new(_0: number): rayleigh_distribution;
  };
  saspoint5_distribution: {
    new(_0: number, _1: number): saspoint5_distribution;
  };
  skew_normal_distribution: {
    new(_0: number, _1: number, _2: number): skew_normal_distribution;
  };
  triangular_distribution: {
    new(_0: number, _1: number, _2: number): triangular_distribution;
  };
  von_mises_distribution: {
    new(_0: number, _1: number): von_mises_distribution;
  };
  fft: {
    new(_0: number): fft;
  };
  real_fft: {
    new(_0: number): real_fft;
  };
  fft_axis(_0: any, _1: any, _2: number): any;
  inverse_fft_axis(_0: any, _1: any, _2: number): any;
  real_fft_axis(_0: any, _1: any, _2: number): any;
  power_spectrum_axis(_0: any, _1: any, _2: number): any;
  power_spectrum(_0: any): any;
  makima(_0: any, _1: any, _2: any): any;
  pchip(_0: any, _1: any, _2: any): any;
  barycentric_rational(_0: any, _1: any, _2: any): any;
  barycentric_rational(_0: any, _1: any, _2: any, _3: number): any;
  cardinal_cubic_b_spline(_0: any, _1: number, _2: number, _3: any): any;
  catmull_rom(_0: any, _1: any): any;
  catmull_rom(_0: any, _1: any, _2: any): any;
  catmull_rom_parameters(_0: any): any;
  catmull_rom_parameters(_0: any, _1: any): any;
  daubechies_scaling(_0: number, _1: number): number;
  daubechies_scaling(_0: number, _1: number, _2: any): number;
  daubechies_scaling_array(_0: number, _1: any): any;
  daubechies_scaling_array(_0: number, _1: any, _2: any): any;
  daubechies_wavelet(_0: number, _1: number): number;
  daubechies_wavelet(_0: number, _1: number, _2: any): number;
  daubechies_wavelet_array(_0: number, _1: any): any;
  daubechies_wavelet_array(_0: number, _1: any, _2: any): any;
  daubechies_wavelet_transform(_0: any, _1: number, _2: number, _3: any, _4: any): any;
  daubechies_wavelet_transform(_0: any, _1: number, _2: number, _3: any, _4: any, _5: any): any;
  test_function(_0: any, _1: any): any;
  test_function_array(_0: any, _1: any): any;
  differential_evolution(_0: any, _1: any, _2: any): any;
  differential_evolution(_0: any, _1: any, _2: any, _3: any): any;
  jso(_0: any, _1: any, _2: any): any;
  jso(_0: any, _1: any, _2: any, _3: any): any;
  random_search(_0: any, _1: any, _2: any): any;
  random_search(_0: any, _1: any, _2: any, _3: any): any;
  cma_es(_0: any, _1: any, _2: any): any;
  cma_es(_0: any, _1: any, _2: any, _3: any): any;
  multilevel_coordinate_search(_0: any, _1: any, _2: any): any;
  multilevel_coordinate_search(_0: any, _1: any, _2: any, _3: any): any;
  turbo(_0: any, _1: any, _2: any): any;
  turbo(_0: any, _1: any, _2: any, _3: any): any;
  dycors(_0: any, _1: any, _2: any): any;
  dycors(_0: any, _1: any, _2: any, _3: any): any;
  nsga2(_0: any, _1: any, _2: any): any;
  nsga2(_0: any, _1: any, _2: any, _3: any): any;
  nsga2_optimizer: {
    new(_0: any, _1: any): nsga2_optimizer;
    new(_0: any, _1: any, _2: any): nsga2_optimizer;
  };
  qlognehvi(_0: any, _1: any, _2: any): any;
  qlognehvi(_0: any, _1: any, _2: any, _3: any): any;
  qlognehvi_optimizer: {
    new(_0: any, _1: any): qlognehvi_optimizer;
    new(_0: any, _1: any, _2: any): qlognehvi_optimizer;
  };
  hypervolume(_0: any, _1: any): number;
  pareto_polish(_0: any, _1: any, _2: any, _3: any): any;
  pareto_polish(_0: any, _1: any, _2: any, _3: any, _4: any): any;
  gradient_optimizer: {};
  gradient_descent(_0: any, _1: any): gradient_optimizer;
  gradient_descent(_0: any, _1: any, _2: any): gradient_optimizer;
  nesterov(_0: any, _1: any): gradient_optimizer;
  nesterov(_0: any, _1: any, _2: any): gradient_optimizer;
  lbfgs(_0: any, _1: any): gradient_optimizer;
  lbfgs(_0: any, _1: any, _2: any): gradient_optimizer;
  trust_region_newton(_0: any, _1: any): gradient_optimizer;
  trust_region_newton(_0: any, _1: any, _2: any): gradient_optimizer;
  tanh_sinh(_0: any, _1: number, _2: number, _3: any): any;
  tanh_sinh(_0: any, _1: number, _2: number): any;
  exp_sinh(_0: any, _1: number, _2: number, _3: any): any;
  exp_sinh(_0: any, _1: number, _2: number): any;
  gauss_kronrod(_0: any, _1: number, _2: number, _3: any): any;
  gauss_kronrod(_0: any, _1: number, _2: number): any;
  gauss(_0: any, _1: number, _2: number, _3: any): any;
  gauss(_0: any, _1: number, _2: number): any;
  leja_legendre(_0: any, _1: number, _2: number, _3: any): any;
  leja_legendre(_0: any, _1: number, _2: number): any;
  leja_jacobi(_0: any, _1: number, _2: number, _3: any): any;
  leja_jacobi(_0: any, _1: number, _2: number): any;
  toms748_solve(_0: any, _1: number, _2: number, _3: any): any;
  toms748_solve(_0: any, _1: number, _2: number): any;
  bisect(_0: any, _1: number, _2: number, _3: any): any;
  bisect(_0: any, _1: number, _2: number): any;
  sparse_grid(_0: any, _1: any, _2: any, _3: any): any;
  sparse_grid(_0: any, _1: any, _2: any): any;
  sinh_sinh(_0: any, _1: any): any;
  sinh_sinh(_0: any): any;
  leja_hermite(_0: any, _1: any): any;
  leja_hermite(_0: any): any;
  leja_laguerre(_0: any, _1: any): any;
  leja_laguerre(_0: any): any;
  gauss_hermite(_0: any, _1: any): any;
  gauss_hermite(_0: any): any;
  gauss_laguerre(_0: any, _1: any): any;
  gauss_laguerre(_0: any): any;
  gauss_jacobi(_0: any, _1: any): any;
  gauss_jacobi(_0: any): any;
  ooura_fourier_sin(_0: any, _1: number, _2: any): any;
  ooura_fourier_sin(_0: any, _1: number): any;
  ooura_fourier_cos(_0: any, _1: number, _2: any): any;
  ooura_fourier_cos(_0: any, _1: number): any;
  newton_raphson_iterate(_0: any, _1: number, _2: number, _3: number, _4: any): any;
  newton_raphson_iterate(_0: any, _1: number, _2: number, _3: number): any;
  halley_iterate(_0: any, _1: number, _2: number, _3: number, _4: any): any;
  halley_iterate(_0: any, _1: number, _2: number, _3: number): any;
  schroder_iterate(_0: any, _1: number, _2: number, _3: number, _4: any): any;
  schroder_iterate(_0: any, _1: number, _2: number, _3: number): any;
  polynomial_basins(_0: any, _1: boolean, _2: number, _3: number, _4: any): any;
  polynomial_basins(_0: any, _1: boolean, _2: number, _3: number): any;
  polynomial_roots(_0: any): any;
  polynomial_roots_companion_matrix(_0: any): any;
  multivariate_newton(_0: any, _1: any): any;
  multivariate_newton(_0: any, _1: any, _2: number): any;
  multivariate_newton(_0: any, _1: any, _2: number, _3: number): any;
  multivariate_halley(_0: any, _1: any): any;
  multivariate_halley(_0: any, _1: any, _2: number): any;
  multivariate_halley(_0: any, _1: any, _2: number, _3: number): any;
  trend_filter(_0: any, _1: number, _2: number): any;
  trend_filter(_0: any): any;
  wavelet_denoise(_0: any): any;
  wavelet_denoise(_0: any, _1: any, _2: number): any;
  wavelet_denoise(_0: any, _1: any, _2: number, _3: any): any;
  wavelet_denoise(_0: any, _1: any, _2: number, _3: any, _4: number): any;
  wavelet_transform(_0: any, _1: any, _2: number): any;
  wavelet_transform(_0: any, _1: any, _2: number, _3: number): any;
  inverse_wavelet_transform(_0: any, _1: any, _2: number): any;
  inverse_wavelet_transform(_0: any, _1: any, _2: number, _3: number): any;
  denoise(_0: any): any;
  trend_filter_select(_0: any): any;
  wavelet_denoise_select(_0: any): any;
  wavelet_levels(_0: number, _1: any, _2: number): number;
  mean(_0: any): number;
  variance(_0: any): number;
  sample_variance(_0: any): number;
  skewness(_0: any): number;
  kurtosis(_0: any): number;
  excess_kurtosis(_0: any): number;
  median(_0: any): number;
  median_absolute_deviation(_0: any): number;
  interquartile_range(_0: any): number;
  gini_coefficient(_0: any): number;
  sample_gini_coefficient(_0: any): number;
  hoyer_sparsity(_0: any): number;
  mean_and_sample_variance(_0: any): any;
  covariance(_0: any, _1: any): number;
  correlation_coefficient(_0: any, _1: any): number;
  simple_ordinary_least_squares(_0: any, _1: any): any;
  one_sample_t_test(_0: any, _1: number): any;
  one_sample_z_test(_0: any, _1: number): any;
  two_sample_t_test(_0: any, _1: any): any;
  two_sample_z_test(_0: any, _1: any): any;
  paired_samples_t_test(_0: any, _1: any): any;
  runs_above_and_below_threshold(_0: any, _1: number): any;
  runs_above_and_below_median(_0: any): any;
  anderson_darling_normality_statistic(_0: any): number;
  ljung_box(_0: any, _1: number, _2: number): any;
}

export type MainModule = WasmModule & typeof RuntimeExports & EmbindModule;
export default function MainModuleFactory (options?: unknown): Promise<MainModule>;
