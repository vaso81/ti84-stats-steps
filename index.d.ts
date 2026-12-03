export type InvNormTail = 'LEFT' | 'RIGHT' | 'CENTER';

export interface StepResult {
  value: number;
  rounded: number;
  steps: string[];
  ti84: string;
  keystrokes: string;
}

export interface NormalCdfResult extends StepResult {
  zLower: number;
  zUpper: number;
}

export interface InvNormResult extends StepResult {
  z: number;
  tail: InvNormTail;
  /** Only for tail = 'CENTER': [lower cutoff, upper cutoff]. */
  bounds?: [number, number];
}

export interface BinomCdfResult extends StepResult {
  /** P(X >= k + 1) = 1 - P(X <= k) */
  complement: number;
}

export interface ConfidenceIntervalResult {
  lower: number;
  upper: number;
  marginOfError: number;
  criticalValue: number;
  standardError: number;
  level: number;
  steps: string[];
  ti84: string;
  keystrokes: string;
}

export interface TConfidenceIntervalResult extends ConfidenceIntervalResult {
  df: number;
}

/** Use -1e99 / 1e99 (TI-84 convention) or ±Infinity for unbounded tails. */
export function normalcdf(lower: number, upper: number, mean?: number, sd?: number): NormalCdfResult;
export function invNorm(area: number, mean?: number, sd?: number, tail?: InvNormTail): InvNormResult;
export function binompdf(n: number, p: number, k: number): StepResult;
export function binomcdf(n: number, p: number, k: number): BinomCdfResult;
/** level accepts 0.95 or 95. */
export function zConfidenceInterval(opts: { mean: number; sd: number; n: number; level?: number }): ConfidenceIntervalResult;
export function tConfidenceInterval(opts: { mean: number; s: number; n: number; level?: number }): TConfidenceIntervalResult;
export function standardNormalCdf(z: number): number;
export function standardNormalInv(p: number): number;
export function studentTCdf(t: number, df: number): number;
export function studentTInv(p: number, df: number): number;
export const TI_INFINITY: number;
