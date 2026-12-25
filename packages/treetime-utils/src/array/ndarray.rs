use crate::make_error;
use eyre::Report;
use itertools::Itertools;
use ndarray::{Array, Array1, Array2, ArrayBase, ArrayView, Axis, Data, Dimension, Ix1, Ix2, ShapeBuilder, Zip};
use ndarray_stats::QuantileExt;
use ndarray_stats::errors::MinMaxError;
use num_traits::float::FloatCore;
use num_traits::real::Real;
use num_traits::{Float, Zero};
use ordered_float::OrderedFloat;
use std::f64::consts::E;
use std::ops::AddAssign;

pub fn first<T: Copy>(a: &Array1<T>) -> T {
  a[0]
}

pub fn last<T: Copy>(a: &Array1<T>) -> T {
  a[a.len() - 1]
}

pub fn outer<T: 'static + Real>(a: &Array1<T>, b: &Array1<T>) -> Result<Array2<T>, Report> {
  let a = a.to_shape((a.len(), 1))?.into_dimensionality::<Ix2>()?;
  let b = b.to_shape((1, b.len()))?.into_dimensionality::<Ix2>()?;
  Ok(a.dot(&b))
}

pub fn argmax_first<T: PartialOrd>(arr: &ArrayView<T, Ix1>) -> Option<usize> {
  if arr.is_empty() {
    return None;
  }
  let mut max_idx = 0;
  let mut max_val = &arr[0];
  for (i, val) in arr.iter().enumerate().skip(1) {
    if val > max_val {
      max_idx = i;
      max_val = val;
    }
  }
  Some(max_idx)
}

pub fn argmax_first_within<S: Data<Elem = f64>>(arr: &ArrayBase<S, Ix1>, tolerance: f64) -> Option<usize> {
  argmax_all_within(arr, tolerance).next()
}

pub fn argmax_all_within<S: Data<Elem = f64>>(
  arr: &ArrayBase<S, Ix1>,
  tolerance: f64,
) -> impl Iterator<Item = usize> + '_ {
  let lowest = arr
    .iter()
    .copied()
    .filter(|value| !value.is_nan())
    .reduce(f64::max)
    .map(|max| max - tolerance);
  arr
    .iter()
    .positions(move |&value| lowest.is_some_and(|lowest| value >= lowest))
}

pub fn max_or<S: Data<Elem = f64>>(arr: &ArrayBase<S, Ix1>, default: f64) -> Result<f64, Report> {
  Ok(max_of(arr)?.unwrap_or(default))
}

pub fn min_or<S: Data<Elem = f64>>(arr: &ArrayBase<S, Ix1>, default: f64) -> Result<f64, Report> {
  match arr.min() {
    Ok(&min) => Ok(min),
    Err(MinMaxError::EmptyInput) => Ok(default),
    Err(MinMaxError::UndefinedOrder) => make_error!("The minimum of the array is undefined: the array holds NaN"),
  }
}

pub fn is_max_above<S: Data<Elem = f64>>(arr: &ArrayBase<S, Ix1>, threshold: f64) -> Result<bool, Report> {
  Ok(max_of(arr)?.is_some_and(|max| max >= threshold))
}

pub fn minimum<T: Copy + PartialOrd, D: Dimension>(x: &Array<T, D>, y: &Array<T, D>) -> Array<T, D> {
  assert_eq!(x.shape(), y.shape());
  Zip::from(x).and(y).map_collect(|&a, &b| if a < b { a } else { b })
}

pub fn maximum<T: Copy + PartialOrd, D: Dimension>(x: &Array<T, D>, y: &Array<T, D>) -> Array<T, D> {
  assert_eq!(x.shape(), y.shape());
  Zip::from(x).and(y).map_collect(|&a, &b| if a > b { a } else { b })
}

pub fn clamp_min<T: Copy + PartialOrd, D: Dimension>(a: &Array<T, D>, lower: T) -> Array<T, D> {
  a.mapv(|x| num_traits::clamp_min(x, lower))
}

pub fn clamp_max<T: Copy + PartialOrd, D: Dimension>(a: &Array<T, D>, upper: T) -> Array<T, D> {
  a.mapv(|x| num_traits::clamp_max(x, upper))
}

pub fn clamp<T: Copy + PartialOrd, D: Dimension>(a: &Array<T, D>, lower: T, upper: T) -> Array<T, D> {
  a.mapv(|x| num_traits::clamp(x, lower, upper))
}

pub fn exp<T, S, D>(arr: &ArrayBase<S, D>) -> Array<T, D>
where
  T: Float + From<f64>,
  S: Data<Elem = T>,
  D: Dimension,
{
  arr.mapv(|x| Float::exp(x))
}

pub fn log<T: Float + From<f64>, D: Dimension>(arr: &Array<T, D>) -> Array<T, D> {
  arr.mapv(|x| Float::log(x, E.into()))
}

pub fn zeros<T, D, Sh>(shape: Sh) -> Array<T, D>
where
  T: Zero + Clone,
  D: Dimension,
  Sh: ShapeBuilder<Dim = D>,
{
  Array::<T, D>::zeros(shape)
}

#[inline]
pub fn cumsum_axis<T: Copy + AddAssign, D: Dimension>(a: &Array<T, D>, axis: Axis) -> Array<T, D> {
  let mut result = a.to_owned();
  result.accumulate_axis_inplace(axis, |&prev, curr| *curr += prev);
  result
}

pub fn reverse<T: Clone, S: Data<Elem = T>>(arr: &ArrayBase<S, Ix1>) -> Array1<T> {
  let mut reversed = arr.view().to_owned();
  reverse_inplace(&mut reversed);
  reversed
}

pub fn reverse_inplace<T>(arr: &mut Array1<T>) {
  arr.invert_axis(Axis(0));
}

pub fn sorted<T: FloatCore + Clone>(arr: &Array1<T>) -> Array1<T> {
  let mut result = arr.clone();
  sort_inplace(&mut result);
  result
}

pub fn partition_point<T, S: Data<Elem = T>>(arr: &ArrayBase<S, Ix1>, mut pred: impl FnMut(&T) -> bool) -> usize {
  if let Some(values) = arr.as_slice() {
    values.partition_point(pred)
  } else {
    arr.iter().take_while(|&value| pred(value)).count()
  }
}

pub fn sort_inplace<T: FloatCore>(arr: &mut Array1<T>) {
  if let Some(values) = arr.as_slice_mut() {
    values.sort_by_key(|x| OrderedFloat(*x));
  } else {
    *arr = Array1::from_iter(arr.iter().copied().sorted_by_key(|x| OrderedFloat(*x)));
  }
}

fn max_of<S: Data<Elem = f64>>(arr: &ArrayBase<S, Ix1>) -> Result<Option<f64>, Report> {
  match arr.max() {
    Ok(&max) => Ok(Some(max)),
    Err(MinMaxError::EmptyInput) => Ok(None),
    Err(MinMaxError::UndefinedOrder) => make_error!("The maximum of the array is undefined: the array holds NaN"),
  }
}
