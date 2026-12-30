;;; -*- Lisp -*-

;;; PACKAGE-BOUNDARY POLICY: see tests/package.lisp and tests/tests.lisp
;;; for why this suite lives in LFT-TESTS and reaches into
;;; LINEAR-FRACTIONAL-TRANSFORMATION's internal (non-exported) symbols
;;; via the `lft::foo` prefix.
;;;
;;; This file exercises lft-stream.lisp, which builds the infinite
;;; continued-fraction-stream machinery (LFT-STREAM objects) on top of
;;; lft.lisp's single LFT workhorse predicates/conversions: comparison
;;; against rationals, sign/zero decomposition, digit emission, and
;;; conversion back to double-float, plus the low-level rational-domain
;;; stream generators (%EXP-RAT, %LOG-RAT, %RAT-POW, %RAT-ATAN,
;;; %RAT-TAN) that lft-arith.lisp builds its public transcendental
;;; functions on top of.
;;;
;;; NOTE ON CPS RECEIVER SIGNATURES: LFT-STREAM-GREATER-THAN-RAT,
;;; LFT-STREAM-LESS-THAN-RAT, LFT-STREAM-MINUS-P, LFT-STREAM-PLUS-P, and
;;; LFT-STREAM-NON-NEGATIVE-P all call their RECEIVE-TRUE/RECEIVE-FALSE
;;; (or IF-ALWAYS-.../IF-NEVER-...) continuations with the (possibly
;;; refined) LFT-STREAM itself, not a plain boolean -- so tests use
;;; receiver lambdas that discard their argument and return a sentinel
;;; keyword to record which branch fired.
;;;
;;; NOTE ON NAMED CONSTANTS: SQRT-TWO and PHI (both exported, used bare
;;; here) are CIRCULAR-LFT-STREAM instances -- infinite, non-terminating
;;; streams -- making them convenient, always-irrational fixtures that
;;; never hit the exact-rational-stream termination edge cases covered
;;; separately in tests.lisp's LFT-STREAM->DOUBLE-EXACT-RATIONAL-
;;; REGRESSION test.

(in-package "LFT-TESTS")

(in-suite lft-suite)

(defun stream-approx= (actual expected &optional (epsilon 1d-9))
  "Return true if ACTUAL (a rational, integer, or LFT-STREAM) converts to
a double-float within EPSILON of the double-float EXPECTED."
  (let ((actual-double (if (numberp actual)
                            (coerce actual 'double-float)
                            (lft::lft-stream->double actual))))
    (< (abs (- actual-double expected)) epsilon)))

;;; -------------------------------------------------------------------
;;; Named circular-stream constants
;;; -------------------------------------------------------------------

(test circular-lft-stream-constants
  (is (stream-approx= sqrt-two 1.4142135623730951d0))
  (is (stream-approx= phi 1.618033988749895d0)))

;;; -------------------------------------------------------------------
;;; lft-stream-greater-than-rat / lft-stream-less-than-rat
;;; -------------------------------------------------------------------

(test lft-stream-greater-than-rat
  (is (eq :true (lft::lft-stream-greater-than-rat
                 sqrt-two 1
                 (lambda (s) (declare (ignore s)) :true)
                 (lambda (s) (declare (ignore s)) :false))))
  (is (eq :false (lft::lft-stream-greater-than-rat
                  sqrt-two 2
                  (lambda (s) (declare (ignore s)) :true)
                  (lambda (s) (declare (ignore s)) :false)))))

(test lft-stream-less-than-rat
  (is (eq :true (lft::lft-stream-less-than-rat
                 sqrt-two 2
                 (lambda (s) (declare (ignore s)) :true)
                 (lambda (s) (declare (ignore s)) :false))))
  (is (eq :false (lft::lft-stream-less-than-rat
                  sqrt-two 1
                  (lambda (s) (declare (ignore s)) :true)
                  (lambda (s) (declare (ignore s)) :false)))))

;;; -------------------------------------------------------------------
;;; lft-stream-minus-p / lft-stream-plus-p / lft-stream-non-negative-p
;;; -------------------------------------------------------------------

(test lft-stream-plus-p
  (is (eq :always (lft::lft-stream-plus-p
                   sqrt-two
                   (lambda (s) (declare (ignore s)) :always)
                   (lambda (s) (declare (ignore s)) :never)))))

(test lft-stream-minus-p
  (is (eq :always (lft::lft-stream-minus-p
                   (negate sqrt-two)
                   (lambda (s) (declare (ignore s)) :always)
                   (lambda (s) (declare (ignore s)) :never)))))

(test lft-stream-non-negative-p
  (is (eq :yes (lft::lft-stream-non-negative-p
                sqrt-two
                (lambda (s) (declare (ignore s)) :yes)
                (lambda (s) (declare (ignore s)) :no))))
  (is (eq :no (lft::lft-stream-non-negative-p
               (negate sqrt-two)
               (lambda (s) (declare (ignore s)) :yes)
               (lambda (s) (declare (ignore s)) :no)))))

;;; -------------------------------------------------------------------
;;; lft-stream-zero-p / zerop
;;; -------------------------------------------------------------------

(test lft-stream-zero-p
  (is (eq t (lft::lft-stream-zero-p (lft::->lft-stream 0))))
  (is (eq nil (lft::lft-stream-zero-p sqrt-two))))

(test zerop-lft-stream
  (is-true (zerop (lft::->lft-stream 0)))
  (is-false (zerop sqrt-two)))

;;; -------------------------------------------------------------------
;;; Arithmetic on lft-stream via funcall-lft / add2 / multiply2 /
;;; negate / reciprocal
;;; -------------------------------------------------------------------

(test lft-stream-arithmetic
  (is (stream-approx= (+ 1 sqrt-two) 2.414213562373095d0))
  (is (stream-approx= (+ sqrt-two 1) 2.414213562373095d0))
  (is (stream-approx= (* 2 sqrt-two) 2.8284271247461903d0))
  (is (stream-approx= (* sqrt-two 2) 2.8284271247461903d0))
  (is (stream-approx= (negate sqrt-two) -1.4142135623730951d0))
  (is (stream-approx= (reciprocal sqrt-two) 0.7071067811865476d0)))

;;; -------------------------------------------------------------------
;;; lft-stream-decompose-digit / lft-stream-decompose-sign /
;;; canonicalize-lft-stream
;;; -------------------------------------------------------------------

(test lft-stream-decompose-digit
  (multiple-value-bind (digit remainder) (lft::lft-stream-decompose-digit sqrt-two)
    ;; The first continued-fraction digit of sqrt(2) is the LFT 2x+1 (over
    ;; 1), and the remainder stream still converges to the same value
    ;; sqrt(2) decomposes into (the digit undoes to reconstruct it).
    (is (= 2 (slot-value digit 'lft::a)))
    (is (= 1 (slot-value digit 'lft::b)))
    (is (= 0 (slot-value digit 'lft::c)))
    (is (= 1 (slot-value digit 'lft::d)))
    (is (stream-approx= remainder 0.20710678118654757d0))))

(test lft-stream-decompose-sign
  ;; A positive stream decomposes with the identity sign (LFT-SIGN-
  ;; POSITIVE, x) and an unchanged remainder.
  (multiple-value-bind (sign remainder) (lft::lft-stream-decompose-sign sqrt-two)
    (is (eq sign lft::lft-sign-positive))
    (is (stream-approx= remainder 1.4142135623730951d0)))
  ;; A negative stream decomposes with LFT-SIGN-NEGATIVE and a remainder
  ;; equal to the reciprocal of its magnitude.
  (multiple-value-bind (sign remainder) (lft::lft-stream-decompose-sign (negate sqrt-two))
    (is (eq sign lft::lft-sign-negative))
    (is (stream-approx= remainder 0.7071067811865476d0)))
  ;; Exactly zero still decomposes successfully (as positive-signed zero).
  (multiple-value-bind (sign remainder) (lft::lft-stream-decompose-sign (lft::->lft-stream 0))
    (is (eq sign lft::lft-sign-positive))
    (is (stream-approx= remainder 0.0d0))))

(test canonicalize-lft-stream
  ;; CANONICALIZE-LFT-STREAM's head is the decomposed sign LFT.
  (is (eq lft::lft-sign-positive (lft::stream-car (lft::canonicalize-lft-stream sqrt-two)))))

(test print-object-on-exact-integer-lft-stream-does-not-hang
  ;; Regression test: printing a plain exact-integer-valued LFT-STREAM
  ;; used to hang because LFT-STREAM->LFT-DIGIT-STREAM alternated
  ;; forever between LFT-DIGIT-HIGH/LFT-DIGIT-LOW once the stream's
  ;; final term collapsed to an EXACT-CONSTANT-VALUE sitting exactly on
  ;; an integer boundary. Fixed by detecting EXACT-CONSTANT-VALUE and
  ;; switching to the already-terminating (->LFT-STREAM value) encoding.
  (is (search "7" (format nil "~a" (lft::->lft-stream 7))))
  (is (search "-3" (format nil "~a" (lft::->lft-stream -3))))
  (is (search "1.25" (format nil "~a" (lft::->lft-stream 5/4)))))

;;; -------------------------------------------------------------------
;;; ->lft-stream (all numeric-type methods)
;;; -------------------------------------------------------------------

(test ->lft-stream-numeric-types
  (is (stream-approx= (lft::->lft-stream 3) 3.0d0))
  (is (stream-approx= (lft::->lft-stream 3/2) 1.5d0))
  (is (stream-approx= (lft::->lft-stream 1.5f0) 1.5d0))
  (is (stream-approx= (lft::->lft-stream 2.25d0) 2.25d0)))

;;; -------------------------------------------------------------------
;;; Low-level rational-domain stream generators used by lft-arith.lisp
;;; -------------------------------------------------------------------

(test exp-rat
  (is (stream-approx= (lft::%exp-rat 1) 2.718281828459045d0)))

(test log-rat
  (is (stream-approx= (lft::%log-rat 3/2) 0.4054651081081644d0)))

(test rat-pow
  (is (stream-approx= (lft::%rat-pow 2 1/2) 1.4142135623730951d0)))

(test rat-atan
  (is (stream-approx= (lft::%rat-atan 1/2) 0.4636476090008061d0)))

(test rat-tan
  (is (stream-approx= (lft::%rat-tan 1/2) 0.5463024898437905d0)))

;;; -------------------------------------------------------------------
;;; Exported stream-building primitives / constants
;;; -------------------------------------------------------------------

(test euler-gompertz-constant
  (is (stream-approx= euler-gompertz 0.5963473623231941d0)))

(test big-k-stream-sanity
  ;; BIG-K-STREAM (cons-stream 1 ...) (cons-stream 1 ...) builds the LFT
  ;; 0 1 / 1 1 (i.e. 1/(1+...)) at its head -- a basic sanity check that
  ;; it produces a well-formed, convertible LFT-STREAM rather than
  ;; testing a specific continued fraction's convergence target.
  (let ((s (lft::big-k-stream (lft::ones) (lft::ones))))
    (is (typep s 'lft::lft-stream))
    (is (numberp (lft::lft-stream-truncate s)))))

;;; -------------------------------------------------------------------
;;; Exact rational streams: sign, printing, and comparison with
;;; rationals.  Negative rationals used to get negative tails, and the
;;; comparisons used to refine an exhausted stream forever.
;;; -------------------------------------------------------------------

(test negative-rational-stream-sign
  (is (eq t (guarded (lft::lft-stream-minus-p (exact-stream -1/2)
                                              (constantly t) (constantly nil))))))

(test negative-rational-stream-prints-with-sign
  (is (equal "#<LFT-STREAM -0.5>" (guarded (princ-to-string (exact-stream -1/2))))))

(test exact-stream-less-than-rational
  (is (eq t (guarded (stream-less-than? (exact-stream 3) 4))))
  (is (eq t (guarded (stream-less-than? (exact-stream 0) 1)))))

(test exact-stream-greater-than-rational
  (is (eq t (guarded (stream-greater-than? (exact-stream 5/2) 2)))))

;;; -------------------------------------------------------------------
;;; %SQRT-RAT against integer square roots
;;; -------------------------------------------------------------------

(test sqrt-rat-digits
  ;; The first 61 digits of the root of P/Q are ISQRT(10^120 P/Q).
  (dolist (rational '(2 3 5 7 99/100 101/100 1/3 10005 2/1000003))
    (let ((scaled (guarded (lft::lft-stream-truncate
                            (* (sqrt rational) (cl:expt 10 60))))))
      (is (eql (isqrt (cl:floor (cl:* rational (cl:expt 10 120)))) scaled)))))

;;; -------------------------------------------------------------------
;;; Splitting and approximating a stream
;;; -------------------------------------------------------------------

(test lft-stream-split-terminates-between-the-limits
  (flet ((side (stream)
           (guarded (lft::lft-stream-split stream 1 2 (constantly :below) (constantly :above)))))
    (is (eq :below (side (exact-stream 1))))
    (is (eq :above (side (exact-stream 2))))
    (is (eq :below (side (/ (sqrt 2) 2))))
    (is (eq :above (side (sqrt 5))))
    (is (not (null (member (side (/ (sqrt 2) (sqrt 2))) '(:below :above)))))
    (is (not (null (member (side (* (sqrt 2) (sqrt 2))) '(:below :above)))))))

(test approximation-is-close-enough
  (flet ((approximate (stream n-bits)
           (guarded (lft::call-with-approximation
                     stream n-bits (lambda (rational refined)
                                     (declare (ignore refined))
                                     rational)))))
    (is (eql 1/3 (approximate (exact-stream 1/3) 4)))
    (dolist (n-bits '(0 1 8 64 500))
      (let ((square (cl:expt (approximate (sqrt 2) n-bits) 2)))
        (is (cl:< (cl:abs (cl:- square 2)) (cl:* 4 (cl:expt 2 (cl:- n-bits)))))))))

;;; -------------------------------------------------------------------
;;; Digits of many bits
;;; -------------------------------------------------------------------

(defun coefficients (lft)
  (list (slot-value lft 'lft::a) (slot-value lft 'lft::b)
        (slot-value lft 'lft::c) (slot-value lft 'lft::d)))

(defun decompose-digit (lft)
  "Return the digit and the factor, or NIL if no digit is determined."
  (lft::try-decompose-digit lft #'values (constantly nil)))

(defun count-determined-digits (lft limit)
  "Return the number of digits that can be taken from LFT, up to LIMIT."
  (multiple-value-bind (digit factor) (decompose-digit lft)
    (if (or (null digit) (cl:zerop limit))
        0
        (cl:+ 1 (count-determined-digits factor (cl:- limit 1))))))

(test lft-digit-of-one-bit
  (is (equal (coefficients lft::lft-digit-low) (coefficients (lft::lft-digit 1 -1))))
  (is (equal (coefficients lft::lft-digit-zero) (coefficients (lft::lft-digit 1 0))))
  (is (equal (coefficients lft::lft-digit-high) (coefficients (lft::lft-digit 1 1)))))

(test lft-digit-combines-smaller-digits
  ;; Appending the bit e to the digit (n, c) gives the digit (n + 1, 2c + e).
  (dolist (index '(-3 -2 -1 0 1 2 3))
    (dolist (bit '(-1 0 1))
      (is (equal (coefficients (cl:funcall (lft::lft-digit 2 index) (lft::lft-digit 1 bit)))
                 (coefficients (lft::lft-digit 3 (cl:+ (cl:* 2 index) bit))))))))

(test decompose-digit-emits-all-the-determined-bits
  "The digit times the factor is the original, the factor is still within
[0, infinity], and hardly anything is left after the first digit or two."
  (dolist (range '((1 2) (3/2 8/5) (1/1000000 1/999999) (22/7 355/113)
                   (1 10000000001/10000000000) (12345678901234567890 12345678901234567891)
                   (0 1/1000000000000) (99999/100000 100001/100000)))
    (destructuring-bind (low high) range
      ;; X = infinity gives HIGH and x = 0 gives LOW.
      (let ((lft (make-lft (cl:* (cl:numerator high) (cl:denominator low))
                           (cl:* (cl:numerator low) (cl:denominator high))
                           (cl:* (cl:denominator high) (cl:denominator low))
                           (cl:* (cl:denominator high) (cl:denominator low)))))
        (multiple-value-bind (digit factor) (decompose-digit lft)
          (is (equal (coefficients lft) (coefficients (cl:funcall digit factor))))
          (is-true (lft::non-negative-range? factor))
          ;; An end of the range that is exactly 0 has endless digits.
          (unless (cl:zerop low)
            (is-true (<= (count-determined-digits lft 10) 4))))))))

(test huge-values-are-scaled-in-one-step
  ;; 2^100000 (2x + 1)/(x + 1)
  (let ((scale (cl:expt 2 100000)))
    (dolist (lft (list (make-lft (cl:* 2 scale) scale 1 1)
                       (make-lft 1 1 (cl:* 2 scale) scale)))
      (multiple-value-bind (digit factor) (decompose-digit lft)
        (is (equal (coefficients lft) (coefficients (cl:funcall digit factor))))
        (is-true (lft::non-negative-range? factor))
        ;; The power of two is all in the digit.
        (is-true (every (lambda (coefficient) (cl:< (cl:abs coefficient) 100))
                        (coefficients factor)))))))

(test decompose-digit-of-bilft
  ;; Between 1000 and 1001.
  (let ((bilft (make-bilft 1001 1000 1000 1000
                           1 1 1 1)))
    (multiple-value-bind (digit factor) (decompose-digit bilft)
      (is-true (lft::non-negative-range? factor))
      (dolist (x '(0 1/3 5 infinity))
        (dolist (y '(0 1/7 9 infinity))
          (is (eql (cl:funcall bilft x y)
                   (cl:funcall digit (cl:funcall factor x y)))))))))

(test refine-to-precision
  (dolist (n-bits '(0 1 30 500))
    (let ((lft (lft::stream-car (guarded (lft::refine-to-precision lft:pi n-bits)))))
      (is-true (cl:<= (cl:abs (cl:- (cl:funcall lft 0) (cl:funcall lft 'infinity)))
                      (cl:expt 2 (cl:- n-bits))))))
  ;; It stops at an exact value.
  (is (= 22/7 (lft::exact-constant-value
               (lft::stream-car (guarded (lft::refine-to-precision (exact-stream 22/7) 500)))))))
