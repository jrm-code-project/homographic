;;; -*- Lisp -*-

;;; Demonstrations of known, unfixed bugs.
;;;
;;; Every test here asserts the CORRECT behaviour, so every test FAILS
;;; until its bug is fixed.  For that reason they live in
;;; KNOWN-BUGS-SUITE, which is not part of LFT-SUITE.  When a bug is
;;; fixed, move its test to the file covering the fixed source file.

(in-package "LFT-TESTS")

(def-suite known-bugs-suite
  :description "Tests of correct behaviour that fail because of known bugs.")

(in-suite known-bugs-suite)

;;; -------------------------------------------------------------------
;;; An exact zero computed as -1/infinity (here 1 - x^2 at x = 1) becomes
;;; an infinite stream, because BINARY-EXPRESSION->LFT-DIGIT-STREAM
;;; recognizes exact finite values but not an exact infinity.  Its sign
;;; is then never determined.
;;; -------------------------------------------------------------------

(test bug-acos-of-exact-stream-of-one-hangs
  (is (close-to? 0d0 (guarded-double (acos (exact-stream 1))))))

;;; -------------------------------------------------------------------
;;; Wrong answers in lft-arith.lisp and %SQRT-RAT (lft-stream.lisp)
;;; -------------------------------------------------------------------

;;; If these functions are ever extended to return complex numbers, the
;;; expectation of an error should change; a real answer is always wrong.
(test bug-out-of-domain-arguments-return-reals
  (is (of-type? 'error (guarded-double (sqrt -1))))
  (is (of-type? 'error (guarded-double (acos 2))))
  (is (of-type? 'error (guarded-double (asin 3/2))))
  (is (of-type? 'error (guarded-double (acosh 1/2)))))

(test bug-sin-and-cos-of-floats-return-ratios
  (is (of-type? 'single-float (guarded (sin 0.5))))
  (is (of-type? 'double-float (guarded (cos 0.5d0)))))

;;; The root is exactly 2, but its digit stream never settles on the
;;; digits of an exact integer.
(test bug-printing-square-root-of-perfect-square-hangs
  (is (stringp (guarded (princ-to-string (sqrt 4))))))

;;; -------------------------------------------------------------------
;;; cf-stream.lisp
;;; -------------------------------------------------------------------

(test bug-zero-cf-stream-signals-error
  (is (close-to? 0d0 (guarded-double (lft::cf-stream->lft-stream (->cf-stream 0)))))
  (is (stringp (guarded (princ-to-string (->cf-stream 0))))))

(test bug-canonicalize-cf-stream-loses-class
  (is (of-type? 'cf-stream (lft::canonicalize-cf-stream (->cf-stream 22/7)))))

(test bug-limit-stream->cf-stream-exported-but-undefined
  (is (fboundp 'lft:limit-stream->cf-stream)))

;;; -------------------------------------------------------------------
;;; EVALUATE-BILFT (lft.lisp)
;;; -------------------------------------------------------------------

(test bug-evaluate-bilft-limit-at-infinity
  ;; (x + y)/(x + y + 1) tends to 1 as x and y tend to infinity.
  (is (eql 1 (lft::evaluate-bilft 0 1 1 0
                                  0 1 1 1
                                  1 0 1 0))))
