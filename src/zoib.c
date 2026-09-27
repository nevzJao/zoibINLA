/*
 * zoib.c: verossimilhança beta inflacionada em zero e um (ZOIB) para o
 * 'cloglike' do INLA, com a mesma parametrização de inflacao_reg.stan.
 *
 *   p0 = inv_logit(Z0 * gamma0)
 *   p1 = inv_logit(Z1 * gamma1) * (1 - p0)
 *   p2 = 1 - p0 - p1
 *   y | 0 < y < 1 ~ Beta(mu * phi, (1 - mu) * phi)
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
 * Hiperparâmetros (theta), na ordem:
 *   theta[0 .. M2-1]                lam
 *   theta[M2 .. M2+M30-1]           gamma0
 *   theta[M2+M30 .. M2+M30+M31-1]   gamma1
 *
 * Argumentos passados por inla.cloglike.define():
 *   M2, M30, M31        inteiros (use as.integer() no R): colunas de V, Z0 e Z1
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
		if (!args_ok || ny != 1 + ntheta) {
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
