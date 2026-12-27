/*
 * zoib.c: verossimilhança beta ou bessel inflacionada em zero e um para o
 * 'cloglike' do INLA, com a mesma parametrização de inflacao_reg.stan.
 *
 *   p0 = inv_logit(Z0 * gamma0)
 *   p1 = inv_logit(Z1 * gamma1) * (1 - p0)
 *   p2 = 1 - p0 - p1
 *   y | 0 < y < 1 ~ Beta(mu * phi, (1 - mu) * phi)   se family = 0
 *                   Bessel(mu, phi)                  se family = 1
 *                   (Barreto-Souza, Mayrink e Simas, arXiv:2003.05157, eq. 3)
 *   logit(mu) = eta (preditor linear do INLA: X * kap + ...)
 *   log(phi)  = V * lam
 *
 * Dados por observação (inla.mdata(cbind(y, V, Z0, Z1))):
 *   y[0]                            resposta
 *   y[1 .. M2]                      linha de V  (inclui a coluna do intercepto)
 *   y[1+M2 .. M2+M30]               linha de Z0 (inclui a coluna do intercepto)
 *   y[1+M2+M30 .. M2+M30+M31]       linha de Z1 (inclui a coluna do intercepto)
 * Para usar as mesmas covariáveis em p0 e p1 (como no Stan), passe Z0 = Z1 = Z.
 *
 * Modelos com uma só inflação: M30 = 0 significa p0 = 0 (sem zeros) e
 * M31 = 0 significa p1 = 0 (sem uns). zoib_inla() escolhe isso pelos dados.
 *
 * Hiperparâmetros (theta), na ordem:
 *   theta[0 .. M2-1]                lam
 *   theta[M2 .. M2+M30-1]           gamma0
 *   theta[M2+M30 .. M2+M30+M31-1]   gamma1
 *
 * Argumentos passados por inla.cloglike.define():
 *   M2, M30, M31        inteiros (use as.integer() no R): colunas de V, Z0 e Z1
 *   family              inteiro: 0 = beta, 1 = bessel
 *   sigma_phi           desvio-padrão da priori normal de lam      (sigma2)
 *   sigma_infl          desvio-padrão da priori normal de gamma0/1 (sigma3)
 *   init                valores iniciais de theta (vetor de tamanho M2+M30+M31)
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "cgeneric.h"

#define Malloc(n_, type_) (type_ *)malloc((n_) * sizeof(type_))
#define SQR(x_) ((x_)*(x_))

/* log(1 + exp(x)) sem overflow */
static double zoib_log1pexp(double x)
{
	return (x > 0.0 ? x + log1p(exp(-x)) : log1p(exp(x)));
}

/*
 * log(exp(x) * K_1(x)) for x > 0, where K_1 is the modified Bessel function.
 *
 * Do not replace this with bessel_k() from Rmath. INLA evaluates this file
 * inside its own program, where R is not running. On Windows, bessel_k() then
 * comes from R.dll and allocates its work array with R_alloc(), which crashes
 * without an initialised R. This version allocates nothing and has no global
 * state, so it is also safe with several threads.
 */
static double zoib_log_k1_scaled(double x)
{
	const double euler = 0.57721566490153286061;

	if (x <= 2.0) {
		/* Ascending series, Abramowitz & Stegun 9.6.10 and 9.6.11 */
		double q = 0.25 * x * x;
		double term = 1.0;			       /* q^k / (k! (k+1)!) */
		double psi = 1.0 - 2.0 * euler;		       /* psi(k+1) + psi(k+2) */
		double sum_i = 0.0, sum_psi = 0.0;
		for (int k = 0; k < 30; k++) {
			sum_i += term;
			sum_psi += term * psi;
			psi += 1.0 / (k + 1.0) + 1.0 / (k + 2.0);
			term *= q / ((k + 1.0) * (k + 2.0));
			if (term < 1.0e-18) {
				break;
			}
		}
		/* x * K_1(x), which tends to 1 as x goes to zero */
		double xk1 = 1.0 + 2.0 * q * (log(0.5 * x) * sum_i - 0.5 * sum_psi);
		return log(xk1) - log(x) + x;
	}

	/* Temme's continued fraction for K_0 and K_1 (order 0), J. Comput. Phys.
	   19 (1975). It converges faster as x grows. */
	double b = 2.0 * (1.0 + x);
	double d = 1.0 / b;
	double delta = d, h = d;
	double q_prev = 0.0, q_cur = 1.0;
	double a = -0.25, c = 0.25, q = 0.25;
	double s = 1.0 + q * delta;
	for (int i = 2; i < 500; i++) {
		a -= 2.0 * (i - 1);
		c = -a * c / i;
		double q_next = (q_prev - b * q_cur) / a;
		q_prev = q_cur;
		q_cur = q_next;
		q += c * q_next;
		b += 2.0;
		d = 1.0 / (b + a * d);
		delta = (b * d - 1.0) * delta;
		h += delta;
		double ds = q * delta;
		s += ds;
		if (fabs(ds) < 1.0e-16 * fabs(s)) {
			break;
		}
	}
	return 0.5 * log(0.5 * M_PI / x) - log(s) + log((x + 0.5 - 0.25 * h) / x);
}

/* Look up an integer argument by name, in any order; returns -1 if missing */
static int zoib_get_int(inla_cgeneric_data_tp *data, const char *name)
{
	for (int k = 0; k < data->n_ints; k++) {
		if (strcmp(data->ints[k]->name, name) == 0) {
			return data->ints[k]->ints[0];
		}
	}
	return -1;
}

/* Look up a double argument by name, in any order; returns NULL if missing */
static inla_cgeneric_vec_tp *zoib_get_doubles(inla_cgeneric_data_tp *data, const char *name)
{
	for (int k = 0; k < data->n_doubles; k++) {
		if (strcmp(data->doubles[k]->name, name) == 0) {
			return data->doubles[k];
		}
	}
	return NULL;
}

double *inla_cloglike_zoib(inla_cloglike_cmd_tp cmd, double *theta,
			   inla_cgeneric_data_tp *data, int ny, double *y,
			   int nx, double *x, double *result)
{
	double *ret = NULL;
	int M2 = zoib_get_int(data, "M2");
	int M30 = zoib_get_int(data, "M30");
	int M31 = zoib_get_int(data, "M31");
	int family = zoib_get_int(data, "family");
	int ntheta = M2 + M30 + M31;

	/* zoib_inla() validates the arguments in R. If they are missing anyway,
	   fall back to safe defaults instead of stopping the program. */
	int args_ok = (M2 >= 0 && M30 >= 0 && M31 >= 0);
	if (!args_ok) {
		ntheta = 0;
	}

	switch (cmd) {
	case INLA_CLOGLIKE_INITIAL:
	{
		inla_cgeneric_vec_tp *init = zoib_get_doubles(data, "init");
		ret = Malloc(1 + ntheta, double);
		ret[0] = (double) ntheta;
		for (int j = 0; j < ntheta; j++) {
			ret[1 + j] = (init != NULL && init->len == ntheta ? init->doubles[j] : 0.0);
		}
	}
		break;

	case INLA_CLOGLIKE_LOG_PRIOR:
	{
		/* lam ~ N(0, sigma_phi^2); gamma0, gamma1 ~ N(0, sigma_infl^2) */
		inla_cgeneric_vec_tp *sd_phi = zoib_get_doubles(data, "sigma_phi");
		inla_cgeneric_vec_tp *sd_infl = zoib_get_doubles(data, "sigma_infl");
		double s_phi = (sd_phi != NULL ? sd_phi->doubles[0] : 10.0);
		double s_infl = (sd_infl != NULL ? sd_infl->doubles[0] : 10.0);

		ret = Malloc(1, double);
		ret[0] = 0.0;
		for (int j = 0; j < ntheta; j++) {
			double s = (j < M2 ? s_phi : s_infl);
			ret[0] += -0.5 * log(2.0 * M_PI) - log(s) - 0.5 * SQR(theta[j] / s);
		}
	}
		break;

	case INLA_CLOGLIKE_LOGLIKE:
	{
		/* Missing arguments or wrong number of data columns: return NaN,
		   which makes INLA fail instead of fitting a wrong model */
		if (!args_ok || (family != 0 && family != 1) || ny != 1 + ntheta) {
			for (int i = 0; i < nx; i++) {
				result[i] = NAN;
			}
			break;
		}

		double *lam = theta;
		double *g0 = theta + M2;
		double *g1 = theta + M2 + M30;
		double *v = y + 1;
		double *z0 = y + 1 + M2;
		double *z1 = y + 1 + M2 + M30;

		double lphi = 0.0, eta0 = 0.0, eta1 = 0.0;
		for (int j = 0; j < M2; j++) {
			lphi += v[j] * lam[j];
		}
		for (int j = 0; j < M30; j++) {
			eta0 += z0[j] * g0[j];
		}
		for (int j = 0; j < M31; j++) {
			eta1 += z1[j] * g1[j];
		}

		/* log de inv_logit(e) = -log1pexp(-e); log de 1 - inv_logit(e) = -log1pexp(e) */
		double log_p0 = -zoib_log1pexp(-eta0);
		double log_1mp0 = -zoib_log1pexp(eta0);
		double log_q1 = -zoib_log1pexp(-eta1);
		double log_1mq1 = -zoib_log1pexp(eta1);

		/* A part without coefficients is not in the model: its probability
		   is exactly zero, not inv_logit(0) = 0.5 */
		if (M30 == 0) {
			log_p0 = -INFINITY;
			log_1mp0 = 0.0;
		}
		if (M31 == 0) {
			log_q1 = -INFINITY;
			log_1mq1 = 0.0;
		}
		double yy = y[0];

		if (yy == 0.0) {
			/* log p0: não depende de mu */
			for (int i = 0; i < nx; i++) {
				result[i] = log_p0;
			}
		} else if (yy == 1.0) {
			/* log p1 = log q1 + log(1 - p0): não depende de mu */
			for (int i = 0; i < nx; i++) {
				result[i] = log_q1 + log_1mp0;
			}
		} else if (family == 1) {
			/* log p2 + log-density of the bessel distribution */
			double phi = exp(lphi);
			double ly = log(yy);
			double l1y = log1p(-yy);
			double cte = log_1mq1 + log_1mp0 + lphi - log(M_PI) - 1.5 * (ly + l1y);

			for (int i = 0; i < nx; i++) {
				double mu = 1.0 / (1.0 + exp(-x[i]));
				double log_mu = -zoib_log1pexp(-x[i]);
				double log_1mmu = -zoib_log1pexp(x[i]);
				double r = SQR(yy - mu) / (yy * (1.0 - yy));
				double zeta = sqrt(1.0 + r);
				/* phi - phi * zeta, without cancellation when phi is large */
				double expo = -phi * r / (1.0 + zeta);
				result[i] = cte + log_mu + log_1mmu + expo
				    + zoib_log_k1_scaled(phi * zeta) - log(zeta);
			}
		} else {
			/* log p2 + beta_proportion_lpdf(y | mu, phi) */
			double phi = exp(lphi);
			double cte = lgamma(phi) + log_1mq1 + log_1mp0;
			double ly = log(yy);
			double l1y = log1p(-yy);

			for (int i = 0; i < nx; i++) {
				double mu = 1.0 / (1.0 + exp(-x[i]));
				/* evita lgamma(0) quando eta é extremo */
				mu = fmin(fmax(mu, 1.0e-12), 1.0 - 1.0e-12);
				double a = mu * phi;
				double b = (1.0 - mu) * phi;
				result[i] = cte - lgamma(a) - lgamma(b) + (a - 1.0) * ly + (b - 1.0) * l1y;
			}
		}
	}
		break;

	case INLA_CLOGLIKE_CDF:
	{
		for (int i = 0; i < nx; i++) {
			result[i] = NAN;
		}
	}
		break;

	case INLA_CLOGLIKE_QUIT:
	default:
		break;
	}

	return (ret);
}
