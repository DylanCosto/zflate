//! Allocations that report failure as `None` instead of aborting, so that the constructors
//! can return an error under an address-space limit (`ulimit -v`), as libdeflate's do.

use std::{alloc::Layout, ptr::NonNull};

/// `N` copies of `value` in a box, built in place rather than on the stack, or `None` if
/// it cannot be allocated.
pub(crate) fn try_boxed_array<T: Clone, const N: usize>(value: T) -> Option<Box<[T; N]>> {
    // SAFETY: `[T; N]` is an array of `N` `T`s.
    unsafe { try_filled::<[T; N], T, N>(value) }
}

/// An array that starts with a cache line, so that no aligned vector in it crosses lines.
#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
#[repr(C, align(64))]
pub(crate) struct Aligned<T, const N: usize>(pub(crate) [T; N]);

#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
impl<T, const N: usize> std::ops::Deref for Aligned<T, N> {
    type Target = [T; N];

    #[inline(always)]
    fn deref(&self) -> &[T; N] {
        &self.0
    }
}

#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
impl<T, const N: usize> std::ops::DerefMut for Aligned<T, N> {
    #[inline(always)]
    fn deref_mut(&mut self) -> &mut [T; N] {
        &mut self.0
    }
}

/// As [`try_boxed_array`], aligned.
#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
pub(crate) fn try_aligned_array<T: Clone, const N: usize>(value: T) -> Option<Box<Aligned<T, N>>> {
    // SAFETY: `Aligned` starts with its only field, as `repr(C)` has it: an array of `N` `T`s.
    unsafe { try_filled::<Aligned<T, N>, T, N>(value) }
}

/// A box of `A`, which is `N` copies of `value`.
///
/// # Safety
///
/// `A` starts with an array of `N` `T`s, and has nothing else but padding.
unsafe fn try_filled<A, T: Clone, const N: usize>(value: T) -> Option<Box<A>> {
    let layout = Layout::new::<A>();
    let ptr = if layout.size() == 0 {
        NonNull::<A>::dangling().cast::<T>()
    } else {
        // SAFETY: the layout's size is not zero.
        NonNull::new(unsafe { std::alloc::alloc(layout) }.cast::<T>())?
    };
    for i in 0..N {
        // SAFETY: `A` holds `N` `T`s from its start, and `i < N`.
        unsafe { ptr.as_ptr().add(i).write(value.clone()) };
    }
    // SAFETY: the allocation, from the global allocator with `A`'s layout, or no allocation
    // if that has no size, holds `N` initialized `T`s, which are an `A`, so `Box` may own it.
    Some(unsafe { Box::from_raw(ptr.as_ptr().cast::<A>()) })
}

/// `Box::new(value)`, or `None` if the box cannot be allocated.
pub(crate) fn try_box<T>(value: T) -> Option<Box<T>> {
    let layout = Layout::new::<T>();
    if layout.size() == 0 {
        return Some(Box::new(value));
    }
    // SAFETY: the layout's size is not zero.
    let ptr = NonNull::new(unsafe { std::alloc::alloc(layout) }.cast::<T>())?;
    // SAFETY: `ptr` is a new allocation from the global allocator with `T`'s layout, so
    // writing `value` initializes it, and `Box` may own it.
    unsafe {
        ptr.as_ptr().write(value);
        Some(Box::from_raw(ptr.as_ptr()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn allocations_hold_their_values() {
        assert_eq!(
            try_boxed_array::<_, 4>([1i16, 2]).as_deref(),
            Some(&[[1, 2]; 4])
        );
        assert_eq!(try_box([5u32; 1000]).as_deref(), Some(&[5; 1000]));
        assert_eq!(try_box(()), Some(Box::new(())));
        assert_eq!(try_boxed_array::<u8, 0>(1).as_deref(), Some(&[]));
        assert_eq!(try_boxed_array::<(), 3>(()).as_deref(), Some(&[(); 3]));
    }

    #[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
    #[test]
    fn aligned_arrays_are_aligned() {
        let array = try_aligned_array::<u16, 100>(7).expect("memory");
        assert_eq!(**array, [7; 100]);
        assert!(array.as_ptr().addr().is_multiple_of(64));
    }
}
