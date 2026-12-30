;;; -*- Lisp -*-

;;; PACKAGE-BOUNDARY POLICY: see tests/package.lisp and tests/tests.lisp
;;; for why this suite lives in LFT-TESTS and reaches into
;;; LINEAR-FRACTIONAL-TRANSFORMATION's internal (non-exported) symbols
;;; via the `lft::foo` prefix (e.g. `lft::lft-stream->double`,
;;; `lft::->lft-stream`, `lft::log2`, `lft::pi/3`).
;;;
;;; This file exercises lft-arith.lisp, which implements transcendental
;;; functions (exp, log, expt, trigonometric, inverse trigonometric, and
;;; hyperbolic functions) over both exact rationals and infinite
;;; continued-fraction streams (LFT-STREAM objects).
;;;
;;; NOTE ON RESULT SHAPES: many of these functions return a plain
;;; rational/integer for exact inputs (e.g. (exp 0) => 1, (cos 0) => 1,
;;; (asin 0) => 0) but return an LFT-STREAM for inexact/irrational
;;; results. The APPROX= helper below handles both uniformly by only
;;; calling LFT::LFT-STREAM->DOUBLE on actual LFT-STREAM objects.
;;;
;;; NOTE ON A KNOWN, DELIBERATELY-UNFIXED LIMITATION: converting an
;;; LFT-STREAM that was built from an *exact* rational (e.g.
;;; (lft::->lft-stream 1), or the stream that (sqrt 1) would produce)
;;; back to a double via LFT::LFT-STREAM->DOUBLE hangs indefinitely; this
;;; is a pre-existing defect in stream refinement/termination that is
;;; broader than lft-arith.lisp and is out of scope here. Tests
;;; deliberately avoid constructing exact-valued streams directly (e.g.
;;; they call (acos 0) rather than (acos (lft::->lft-stream 0))).

(in-package "LFT-TESTS")

(in-suite lft-suite)

(defconstant +epsilon+ 1d-9
  "Absolute tolerance used when comparing computed double-float
approximations of lft-arith.lisp results against reference values.")

(defun approx= (actual expected &optional (epsilon +epsilon+))
  "Return true if ACTUAL (a rational, integer, or LFT-STREAM) converts to
a double-float within EPSILON of the double-float EXPECTED."
  (let ((actual-double (if (numberp actual)
                            (coerce actual 'double-float)
                            (lft::lft-stream->double actual))))
    (< (abs (- actual-double expected)) epsilon)))

;;; -------------------------------------------------------------------
;;; exp
;;; -------------------------------------------------------------------

(test exp-exact
  (is (= 1 (exp 0))))

(test exp-general
  (is (approx= (exp 1) 2.718281828459045d0))
  (is (approx= (exp -1) 0.36787944117144233d0))
  (is (approx= (exp 2) 7.38905609893065d0)))

;;; -------------------------------------------------------------------
;;; log (including the divide-down-to-exactly-1 fix for powers of two)
;;; -------------------------------------------------------------------

(test log-exact
  (is (= 0 (log 1))))

(test log-general
  (is (approx= (log 2) 0.6931471805599453d0))
  (is (approx= (log 3) 1.0986122886681098d0))
  (is (approx= (log 4) 1.3862943611198906d0))
  (is (approx= (log 1/2) -0.6931471805599453d0)))

(test log-powers-of-two-regression
  ;; LOG-RAT's DIVIDE-DOWN helper used to call %LOG-RAT on exactly 1 when
  ;; dividing an exact power of two all the way down, which signalled a
  ;; SIMPLE-TYPE-ERROR because %LOG-RAT's domain excludes 1. Any power of
  ;; two should log cleanly now.
  (is (approx= (log 8) 2.0794415416798357d0))
  (is (approx= (log 1/4) -1.3862943611198906d0)))

;;; -------------------------------------------------------------------
;;; expt / rat-pow
;;; -------------------------------------------------------------------

(test expt-integer-exponents
  (is (= 8 (expt 2 3)))
  (is (= 1 (expt 0 0)))
  (is (= 0 (expt 0 5)))
  (is (= 1/2 (expt 2 -1))))

(test expt-rational-exponent
  (is (approx= (expt 2 1/2) 1.4142135623730951d0)))

;;; -------------------------------------------------------------------
;;; sqrt / named constants
;;; -------------------------------------------------------------------

(test sqrt-general
  (is (approx= (sqrt 2) 1.4142135623730951d0)))

(test named-constants
  (is (approx= pythagoras 1.4142135623730951d0))
  (is (approx= theodorus 1.7320508075688772d0))
  (is (approx= sqrt-five 2.23606797749979d0))
  (is (approx= pi 3.141592653589793d0)))

;;; -------------------------------------------------------------------
;;; tan
;;; -------------------------------------------------------------------

(test tan-exact
  (is (= 0 (tan 0))))

(test tan-general
  (is (approx= (tan 1) 1.5574077246549023d0)))

;;; -------------------------------------------------------------------
;;; cos / sin
;;; -------------------------------------------------------------------

(test cos-sin-exact
  (is (= 1 (cos 0)))
  (is (= 0 (sin 0))))

(test cos-sin-general
  (is (approx= (cos 1) 0.5403023058681398d0))
  (is (approx= (sin 1) 0.8414709848078965d0)))

;;; -------------------------------------------------------------------
;;; atan (one- and two-argument forms, including the zero-numerator fix)
;;; -------------------------------------------------------------------

(test atan-general
  (is (approx= (atan 1) 0.7853981633974483d0))      ; pi/4
  (is (approx= (atan 1 1) 0.7853981633974483d0))
  (is (approx= (atan -1 1) -0.7853981633974483d0)))

(test atan-zero-numerator-regression
  ;; ATAN-RAT used to fall through to (%RAT-ATAN (/ Y X)) = (%RAT-ATAN 0)
  ;; when Y was exactly 0 and X was positive, but %RAT-ATAN's domain
  ;; excludes 0, signalling a type error. atan(0, positive) should be 0;
  ;; atan(0, negative) should still correctly yield pi via the existing
  ;; MINUSP X branch.
  (is (= 0 (atan 0 1)))
  (is (approx= (atan 0 -1) 3.141592653589793d0)))

;;; -------------------------------------------------------------------
;;; acos / asin (sign-correctness + division-by-zero fixes)
;;; -------------------------------------------------------------------

(test acos-exact-boundaries
  (is (= 0 (acos 1)))
  (is (approx= (acos -1) 3.141592653589793d0))
  (is (approx= (acos 0) 1.5707963267948966d0)))        ; pi/2

(test acos-general
  (is (approx= (acos 1/2) 1.0471975511965979d0))
  (is (approx= (acos -1/2) 2.0943951023931957d0)))

(test asin-exact-boundaries
  (is (= 0 (asin 0))))

(test asin-general
  (is (approx= (asin 1/2) 0.5235987755982989d0)))      ; pi/6

;;; -------------------------------------------------------------------
;;; hyperbolic functions
;;; -------------------------------------------------------------------

(test hyperbolic-exact
  (is (= 0 (sinh 0)))
  (is (= 1 (cosh 0)))
  (is (= 0 (tanh 0)))
  (is (= 0 (atanh 0)))
  (is (= 1 (lft::sech 0))))

(test hyperbolic-general
  (is (approx= (sinh 1) 1.1752011936438014d0))
  (is (approx= (cosh 1) 1.5430806348152437d0))
  (is (approx= (tanh 1) 0.7615941559557649d0))
  (is (approx= (atanh 1/2) 0.5493061443340548d0))
  (is (approx= (lft::coth 1) 1.3130352854993315d0))
  (is (approx= (lft::csch 1) 0.8509181282393216d0)))

;;; -------------------------------------------------------------------
;;; log-base
;;; -------------------------------------------------------------------

(test log-base-general
  (is (approx= (lft::log-base 8 2) 3.0d0)))

;;; -------------------------------------------------------------------
;;; square / cbrt of streams
;;; -------------------------------------------------------------------

(test square-general
  (is (= 9 (square 3)))
  (is (approx= (square pythagoras) 2.0d0)))

(test cbrt-via-stream
  (is (approx= (lft::cbrt (sqrt 2)) 1.122462048309373d0)))

;;; -------------------------------------------------------------------
;;; Functions of exact (finite) streams.  These used to exhaust the
;;; stack, which on Windows can kill SBCL rather than fail the test.
;;; -------------------------------------------------------------------

(test exp-of-exact-stream
  (is (close-to? 1d0 (guarded-double (exp (exact-stream 0)))))
  (is (close-to? 20.085536923187668d0 (guarded-double (exp (exact-stream 3))))))

(test log-of-exact-stream
  (is (close-to? 1.0986122886681098d0 (guarded-double (log (exact-stream 3))))))

(test tan-of-exact-stream
  (is (close-to? 0d0 (guarded-double (tan (exact-stream 0)))))
  (is (close-to? -0.1425465430742778d0 (guarded-double (tan (exact-stream 3))))))

;;; SQRT of a stream used to exhaust the stack outside about [1/3, 5].
(test sqrt-of-stream-far-from-one
  (is (close-to? 0d0 (guarded-double (sqrt (exact-stream 0)))))
  (is (close-to? 0.1d0 (guarded-double (sqrt (exact-stream 1/100)))))
  (is (close-to? 31.622776601683793d0 (guarded-double (sqrt (exact-stream 1000)))))
  (is (close-to? 2.5066282746310007d0 (guarded-double (sqrt (* 2 lft:pi))))))

(test sqrt-of-negative-stream-signals-error
  (is (of-type? 'error (guarded-double (sqrt (exact-stream -2))))))

(test inverse-functions-of-exact-stream
  (is (close-to? 1.5707963267948966d0 (guarded-double (acos (exact-stream 0)))))
  (is (close-to? 1.4292568534704693d0 (guarded-double (asin (exact-stream 99/100)))))
  (is (close-to? 1.4436354751788103d0 (guarded-double (asinh (exact-stream 2))))))

;;; -------------------------------------------------------------------
;;; LOG with a base, and powers of zero
;;; -------------------------------------------------------------------

(test log-with-base
  (is (close-to? 3d0 (guarded-double (log 8 2))))
  (is (close-to? 0.4971498726941338d0 (guarded-double (log lft:pi 10))))
  (is (close-to? 1.8165346841948404d0 (guarded-double (log 8 lft:pi))))
  (is (close-to? 3d0 (guarded-double (log 8 2.0)))))

(test zero-to-stream-power
  (is (of-type? 'division-by-zero (guarded (expt 0 (- lft:pi)))))
  (is (eql 0 (guarded (expt 0 lft:pi))))
  (is (eql 1 (guarded (expt 0 (exact-stream 0))))))

;;; -------------------------------------------------------------------
;;; Domain errors, exact zeros, exact roots, and floats
;;; -------------------------------------------------------------------

(test acos-of-exact-stream-of-one
  (is (close-to? 0d0 (guarded-double (acos (exact-stream 1))))))

;;; If these functions are ever extended to return complex numbers, the
;;; expectation of an error should change; a real answer is always wrong.
(test out-of-domain-arguments-signal-errors
  (is (of-type? 'error (guarded-double (sqrt -1))))
  (is (of-type? 'error (guarded-double (acos 2))))
  (is (of-type? 'error (guarded-double (asin 3/2))))
  (is (of-type? 'error (guarded-double (acosh 1/2)))))

(test sin-and-cos-of-floats-return-floats
  (is (of-type? 'single-float (guarded (sin 0.5))))
  (is (of-type? 'double-float (guarded (cos 0.5d0)))))

(test square-root-of-perfect-square-is-exact
  (is (equal "#<LFT-STREAM 2.>" (guarded (princ-to-string (sqrt 4)))))
  (is (equal "#<LFT-STREAM 0.75>" (guarded (princ-to-string (sqrt 9/16)))))
  (is (equal "#<LFT-STREAM 0.>" (guarded (princ-to-string (sqrt 0))))))

;;; -------------------------------------------------------------------
;;; ATAN: arguments that used to crash, hang, or have no method
;;; -------------------------------------------------------------------

(test atan-of-pi-over-3
  ;; This used to exhaust the stack, killing SBCL on Windows.
  (is (close-to? 0.808448792630022d0 (guarded-double (atan (/ lft:pi 3)))))
  (is (close-to? -0.808448792630022d0 (guarded-double (atan (/ lft:pi -3))))))

(test atan-of-equal-arguments
  (is (close-to? 0.7853981633974483d0 (guarded-double (atan (sqrt 2) (sqrt 2)))))
  (is (close-to? 0.7853981633974483d0
                 (guarded-double (atan (exact-stream 1) (exact-stream 1)))))
  (is (close-to? 0.7853981633974483d0 (guarded-double (asin (/ (sqrt 2) 2)))))
  (is (close-to? 2.356194490192345d0 (guarded-double (acos (/ (sqrt 2) -2))))))

(test atan-in-all-quadrants
  (let ((numbers (list 0 1 -1 (exact-stream 0) (exact-stream 1) (exact-stream -2)
                       (sqrt 2) (- (sqrt 3)))))
    (dolist (y numbers)
      (dolist (x numbers)
        (let ((y-double (to-double y))
              (x-double (to-double x)))
          (unless (and (cl:zerop y-double) (cl:zerop x-double))
            (is (close-to? (cl:atan y-double x-double)
                           (guarded-double (atan y x))))))))))

;;; -------------------------------------------------------------------
;;; EXPT with large bases and exponents, EXP of small rationals, and
;;; hyperbolic functions of rationals
;;; -------------------------------------------------------------------

(test rational-power-with-large-exponent
  (is (close-to? 1448.1546878700494d0 (guarded-double (expt 2 21/2))))
  (is (close-to? 316.22776601683796d0 (guarded-double (expt 10 5/2))))
  (is (close-to? 2.682695795279726d0 (guarded-double (expt 1000 1/7))))
  (is (close-to? 46.76537180435969d0 (guarded-double (expt 1/3 -7/2))))
  (is (close-to? 0.0031622776601683794d0 (guarded-double (expt 10 -5/2)))))

(test exp-of-small-rational
  (is (close-to? 1.0010005001667084d0 (guarded-double (exp 1/1000))))
  (is (close-to? 0.7165313105737893d0 (guarded-double (exp -1/3)))))

(test hyperbolic-functions-of-rationals-are-exact
  (is (of-type? 'lft-stream (sinh 1)))
  (is (of-type? 'lft-stream (cosh 1/2)))
  (is (of-type? 'lft-stream (tanh -1/3)))
  (is (close-to? 1.1752011936438014d0 (guarded-double (sinh 1))))
  (is (close-to? 1.1276259652063807d0 (guarded-double (cosh 1/2))))
  (is (close-to? -0.32151273753163434d0 (guarded-double (tanh -1/3))))
  (is (of-type? 'double-float (sinh 0.5d0))))

;;; -------------------------------------------------------------------
;;; Logarithm of zero, cube roots, and exact powers
;;; -------------------------------------------------------------------

(test log-of-exact-zero-stream-signals-error
  (is (of-type? 'division-by-zero (guarded (log (exact-stream 0)))))
  (is (of-type? 'division-by-zero (guarded (log (- (exact-stream 1/3) 1/3))))))

(test cbrt-of-all-kinds-of-number
  (is (close-to? 1.2599210498948732d0 (guarded-double (lft::cbrt 2))))
  (is (close-to? -1.2599210498948732d0 (guarded-double (lft::cbrt -2))))
  (is (close-to? 1.2599210498948732d0 (guarded-double (lft::cbrt 2.0))))
  (is (close-to? -1.4645918875615233d0 (guarded-double (lft::cbrt (- lft:pi)))))
  (is (close-to? 0d0 (guarded-double (lft::cbrt 0))))
  (is (close-to? 0d0 (guarded-double (lft::cbrt (exact-stream 0))))))

(test rational-roots-are-exact
  (is (equal "#<LFT-STREAM 2.>" (guarded (princ-to-string (lft::cbrt 8)))))
  (is (equal "#<LFT-STREAM -1.5>" (guarded (princ-to-string (lft::cbrt -27/8)))))
  (is (equal "#<LFT-STREAM 0.25>" (guarded (princ-to-string (expt 8 -2/3)))))
  (is (eql (cl:expt 10 40) (lft::exact-root (cl:expt 10 120) 3)))
  (is (null (lft::exact-root (cl:1+ (cl:expt 10 120)) 3)))
  (dolist (degree '(1 2 3 7))
    (dotimes (i 200)
      (let ((root (lft::integer-root (cl:1+ i) degree)))
        (is (cl:<= (cl:expt root degree) (cl:1+ i) (cl:1- (cl:expt (cl:1+ root) degree))))))))

;;; -------------------------------------------------------------------
;;; Streams mixed with floats
;;; -------------------------------------------------------------------

(test stream-arithmetic-with-floats
  (is (close-to? 3.641592653589793d0 (guarded-double (+ lft:pi 0.5))))
  (is (close-to? -1.6415926535897931d0 (guarded-double (- 1.5d0 lft:pi))))
  (is (close-to? 6.283185307179586d0 (guarded-double (* 2.0 lft:pi))))
  (is (close-to? 0.6366197723675814d0 (guarded-double (/ 2.0 lft:pi))))
  ;; Exactly pi/3: 1/3.0 must not be rounded on the way.
  (is (close-to? 1.0471975511965976d0 (guarded-double (/ lft:pi 3.0))))
  (is (of-type? 'division-by-zero (guarded (/ lft:pi 0.0)))))

(test float-base-with-stream
  (is (close-to? 8.824977827076287d0 (guarded-double (expt 2.0 lft:pi))))
  (is (close-to? 0.6055115613982802d0 (guarded-double (log 2.0 lft:pi))))
  (is (of-type? 'double-float (guarded (log 2d0 10)))))

(test power-of-exact-zero-stream
  (is (eql 0 (guarded (expt (exact-stream 0) lft:pi))))
  (is (eql 0 (guarded (expt (exact-stream 0) 1/2)))))

;;; -------------------------------------------------------------------
;;; Comparison and integer division of streams, checked against doubles
;;; -------------------------------------------------------------------

(defun comparison-operands ()
  "Numbers of every supported kind.  Those with equal values are exact, so
comparing any two of them terminates."
  (list 0 -2 5/2 2.5 -0.75d0 (exact-stream 0) (exact-stream -2) (exact-stream 5/2)
        lft:pi (- lft:pi) (sqrt 2)))

(defun involves-stream? (left right)
  (or (of-type? 'lft-stream left) (of-type? 'lft-stream right)))

(test comparisons-involving-streams
  ;; Use one list, so that equal irrational operands are the same object.
  (let ((operands (comparison-operands)))
    (dolist (left operands)
      (dolist (right operands)
        (when (involves-stream? left right)
          (let ((left-double (to-double left))
                (right-double (to-double right)))
            (flet ((agree? (expected actual)
                     (and (not (eq actual :hang))
                          (eq (not expected) (not actual)))))
              (is (agree? (cl:<  left-double right-double) (guarded (<  left right))))
              (is (agree? (cl:<= left-double right-double) (guarded (<= left right))))
              (is (agree? (cl:=  left-double right-double) (guarded (=  left right))))
              (is (agree? (cl:/= left-double right-double) (guarded (/= left right))))
              (is (agree? (cl:>= left-double right-double) (guarded (>= left right))))
              (is (agree? (cl:>  left-double right-double) (guarded (>  left right)))))
            (is (close-to? (cl:max left-double right-double) (guarded-double (max left right))))
            (is (close-to? (cl:min left-double right-double) (guarded-double (min left right))))))))))

(test comparison-of-stream-with-itself
  (is (not (null (guarded (= lft:pi lft:pi)))))
  (is (null (guarded (< lft:pi lft:pi)))))

(test abs-and-signum-of-stream
  (dolist (number (remove-if #'realp (comparison-operands)))
    (is (close-to? (cl:abs (to-double number)) (guarded-double (abs number))))
    (is (close-to? (cl:signum (to-double number)) (guarded-double (signum number))))))

(test integer-division-of-streams
  (flet ((check (expected-function function number divisor)
           (multiple-value-bind (expected-quotient expected-remainder)
               (cl:funcall expected-function (to-double number) (to-double divisor))
             (destructuring-bind (&optional quotient remainder)
                 (let ((result (guarded (multiple-value-list
                                         (cl:funcall function number divisor)))))
                   (if (listp result) result (list result)))
               (is (eql expected-quotient quotient))
               (is (close-to? expected-remainder
                              (if remainder (guarded-double remainder) remainder)))))))
    (dolist (number (append (comparison-operands) (list (exact-stream 7/2) (exact-stream -5/2))))
      (dolist (divisor (list 1 2 -1/2 1.5 (exact-stream -3) (sqrt 3)))
        (when (involves-stream? number divisor)
          (check #'cl:floor    #'floor    number divisor)
          (check #'cl:ceiling  #'ceiling  number divisor)
          (check #'cl:truncate #'truncate number divisor)
          (check #'cl:round    #'round    number divisor))))
    (is (close-to? (cl:mod 22 cl:pi) (guarded-double (mod 22 lft:pi))))
    (is (close-to? (cl:rem (cl:- cl:pi) 2) (guarded-double (rem (- lft:pi) 2))))
    (is (eql 3 (guarded (values (floor lft:pi)))))
    (is (of-type? 'division-by-zero (guarded (floor lft:pi 0))))
    (is (of-type? 'division-by-zero (guarded (floor lft:pi (exact-stream 0)))))))

(test exact-zero-times-irrational-is-exact-zero
  (let ((zero (* (exact-stream 0) (sqrt 3))))
    (is (equal "#<LFT-STREAM 0.>" (guarded (princ-to-string zero))))
    (is (eql 0 (guarded (values (ceiling zero)))))
    (is (eql 0 (guarded (signum zero))))
    (is (not (null (guarded (zerop zero)))))))

;;; -------------------------------------------------------------------
;;; Rational arguments large enough to need several terms combined, and
;;; inverse sines and cosines of rationals.  The expected digits were
;;; computed independently of this library.
;;; -------------------------------------------------------------------

(defun decimal-digits (number n)
  "Return the decimal expansion of NUMBER, an LFT-STREAM, to N places."
  (with-output-to-string (stream)
    (let ((lft::*print-lft-stream-length* n))
      (lft::print-lft-stream-as-decimal number stream))))

(defun starts-with? (prefix string)
  "True if STRING is a string that begins with PREFIX."
  (and (stringp string)
       (eql (mismatch prefix string) (length prefix))))

(test exp-of-large-rational
  (is (starts-with? "1970071114017046993888879352243323125316937985323845789952802991385063850782441193474978076563026889930963817987520226935982981730544612899232627836601528252323205351695845667561922715676027880714224668263140068551685086"
                    (guarded (decimal-digits (exp 1000) 20))))
  (dolist (x '(2 201/100 5 50 499/3 -7/3 -300))
    (is (close-to? (to-double x) (guarded-double (log (exp x))))))
  ;; Just above the limit, the argument is halved.
  (let ((lft::*exp-rat-limit* 3))
    (is (close-to? (cl:exp 7d0) (guarded-double (exp 7))))))

(test trigonometric-functions-of-large-rationals
  (dolist (x '(1 3/2 2 5/2 3 -4 22 355/7 99 100 201 -1000 123456))
    (let ((double (to-double x)))
      (is (close-to? (cl:sin double) (guarded-double (sin x))))
      (is (close-to? (cl:cos double) (guarded-double (cos x))))
      (is (close-to? 1d0 (/ (guarded-double (tan x)) (cl:tan double)))))))

(test arcsine-and-arccosine-of-rationals
  (is (starts-with? "0.339836909454121937096392513391764066388244690332458071431923"
                    (guarded (decimal-digits (asin 1/3) 60))))
  (is (starts-with? "1.119769514998634186686677055845399615895162186403302882375681"
                    (guarded (decimal-digits (asin 9/10) 60))))
  (dolist (x '(-1 -999/1000 -3/5 -1/3 0 1/1000 1/2 3/5 7/10 71/100 9/10 1))
    (is (close-to? (cl:asin (to-double x)) (guarded-double (asin x))))
    (is (close-to? (cl:acos (to-double x)) (guarded-double (acos x)))))
  (is (of-type? 'error (guarded (asin -3/2))))
  (is (of-type? 'error (guarded (acos -3/2)))))

;;; -------------------------------------------------------------------
;;; Infinite results
;;; -------------------------------------------------------------------

(test atanh-of-one-signals-division-by-zero
  (is (of-type? 'division-by-zero (guarded (atanh 1))))
  (is (of-type? 'division-by-zero (guarded (atanh -1))))
  (is (of-type? 'division-by-zero (guarded (atanh 1.0))))
  (is (of-type? 'division-by-zero (guarded (atanh (exact-stream 1)))))
  (is (of-type? 'division-by-zero (guarded (atanh (exact-stream -1))))))

(test using-quotient-by-exact-zero-signals-error
  (dolist (numerator (list 5 (exact-stream 1) lft:pi (- lft:pi)))
    (let ((quotient (/ numerator (exact-stream 0))))
      (is (of-type? 'division-by-zero (guarded-double quotient)))
      (is (of-type? 'division-by-zero (guarded (floor quotient))))
      (is (of-type? 'division-by-zero (guarded (princ-to-string quotient)))))))

;;; -------------------------------------------------------------------
;;; Functions of irrational arguments.  The expected digits were computed
;;; independently of this library.
;;; -------------------------------------------------------------------

(test functions-of-irrationals-to-many-digits
  (is (starts-with? "4.113250378782927517173581815140304502401663943151109610068364709851509785830807327916505153401127967560470820149349216135522720223168206819436347999333"
                    (guarded (decimal-digits (exp (sqrt 2)) 150))))
  (is (starts-with? "0.549306144334054845697622618461262852323745278911374725867347166818747146609304483436807877406866044393985014532978932871184002112965259910526400935383"
                    (guarded (decimal-digits (log (sqrt 3)) 150))))
  (is (starts-with? "0.955316618124509278163857102515757754243414695010005490959698129321912045903976455387391602585628073421601903532021723898849657940231048570773047930662"
                    (guarded (decimal-digits (atan (sqrt 2)) 150))))
  (is (starts-with? "0.987765945992735527069134072078942655906793129516037196038763685502913723093011629399762228737955908137424776933297494252062613191818064491148236591708"
                    (guarded (decimal-digits (sin (sqrt 2)) 150))))
  (is (starts-with? "0.000000721354152696714241184251538217348339441574983197547941072947421366786388286675614936891474604336533746222630526525016278466185945539086879853062"
                    (guarded (decimal-digits (exp (- (sqrt 200))) 150)))))

(defun irrational (rational)
  "Return an LFT-STREAM that is equal to RATIONAL but infinite, so that no
comparison of it with RATIONAL ever terminates."
  (/ (* (sqrt 2) rational (sqrt 2)) 2))

;;; These used to hang, because the argument was compared with a number
;;; that it was exactly equal to.
(test functions-of-irrational-streams-with-rational-values
  (let ((zero (- (sqrt 2) (sqrt 2))))
    (is (close-to? 1d0 (guarded-double (exp zero))))
    (is (close-to? 1d0 (guarded-double (cos zero))))
    (is (close-to? 1d0 (guarded-double (cos (sin lft:pi)))))
    (is (close-to? 0d0 (guarded-double (atan zero))))
    (is (close-to? 0d0 (guarded-double (asinh zero))))
    (is (close-to? 1.5707963267948966d0 (guarded-double (atan 1 zero))))
    (is (close-to? -1.5707963267948966d0 (guarded-double (atan (- (sqrt 3)) zero)))))
  (dolist (x '(1/4 5/11 1/2 1 3/2 2 3 16/5 4 5))
    (let ((stream (irrational x))
          (double (to-double x)))
      (is (close-to? (cl:exp double) (guarded-double (exp stream))))
      (is (close-to? (cl:exp (cl:- double)) (guarded-double (exp (- stream)))))
      (is (close-to? (cl:log double) (guarded-double (log stream))))
      (is (close-to? (cl:tan double) (guarded-double (tan stream))))
      (is (close-to? (cl:sin (cl:- double)) (guarded-double (sin (- stream)))))
      (is (close-to? (cl:atan double) (guarded-double (atan stream))))
      (is (close-to? (cl:sqrt double) (guarded-double (sqrt stream))))))
  (is (close-to? 0.6931471805599453d0 (guarded-double (asinh (exact-stream 3/4)))))
  (is (close-to? 0.6931471805599453d0 (guarded-double (acosh (exact-stream 5/4))))))

(test functions-of-large-and-small-irrationals
  (dolist (scale '(1/1000000 1/100 100 1000000))
    (let* ((stream (* (sqrt 2) scale))
           (double (cl:* (cl:sqrt 2d0) scale)))
      (is (close-to? (cl:log double) (guarded-double (log stream))))
      (is (close-to? (cl:sin double) (guarded-double (sin stream))))
      (is (close-to? (cl:atan double) (guarded-double (atan stream))))
      (is (close-to? (cl:atan (cl:- double)) (guarded-double (atan (- stream)))))
      ;; EXP is slow for arguments beyond *EXP-RAT-LIMIT*.
      (when (cl:< scale 1000)
        (is (close-to? (cl:exp (cl:- double)) (guarded-double (exp (- stream)))))))))

(test atan-of-quotient-by-exact-zero
  (is (close-to? 1.5707963267948966d0
                 (guarded-double (atan (/ lft:pi (exact-stream 0)))))))

(test power-of-negative-rational
  (is (eql 64 (guarded (expt -8 2.0))))
  (is (typep (guarded (expt -8 1/3)) '(and error (not type-error))))
  (is (typep (guarded (expt -8.0 1/3)) '(and error (not type-error)))))

;;; The sign of such a product used to be sought forever, by refining only
;;; the operand that is zero.
(test product-of-irrational-zero-and-reciprocal
  (let ((zero (- (sqrt 2) (sqrt 2))))
    (is (close-to? 0d0 (guarded-double (/ zero lft:pi))))
    (is (close-to? 0d0 (guarded-double (* (/ 1 lft:pi) zero))))
    (is (close-to? 1d0 (guarded-double (exp (/ (sin lft:pi) lft:pi)))))
    (is (close-to? 1d0 (guarded-double (cos (* (sin lft:pi) (exp lft:pi))))))))

(test functions-of-huge-arguments
  "These subtract a multiple of log(2) or pi, rather than halving."
  ;; tan(10^100) and sin(10^22) are well-known tests of argument reduction.
  (is (close-to? 0.4012319619908143d0 (guarded-double (tan (cl:expt 10 100)))))
  (is (close-to? -0.8522008497671888d0 (guarded-double (sin (cl:expt 10 22)))))
  (is (close-to? 0.5232147853951389d0 (guarded-double (cos (cl:expt 10 22)))))
  (is (close-to? -0.4012319619908143d0 (guarded-double (tan (- (cl:expt 10 100))))))
  (is (eql 0.0d0 (guarded-double (exp -20000))))
  (is (close-to? 1.0d0 (guarded-double (tanh 20000))))
  (is (close-to? (cl:exp 0.5d0)
                 (guarded-double (/ (exp 40001/2) (exp 20000))))))

(test argument-reduction-agrees-with-the-kernels
  "Both methods give the same digits.  The low limits must exceed log(2) and
pi, the multiples of which are subtracted."
  (flet ((digits (thunk exp-limit tan-limit)
           (let ((lft::*exp-rat-limit* exp-limit)
                 (lft::*tan-rat-limit* tan-limit))
             (guarded (decimal-digits (cl:funcall thunk) 40)))))
    (dolist (x '(1 7/3 50 355/2 199))
      (dolist (thunk (list (lambda () (exp x))
                           (lambda () (exp (- x)))
                           (lambda () (tan x))
                           (lambda () (tan (- x)))))
        (is (equal (digits thunk 10000 200)
                   (digits thunk 1 4)))))))

(test functions-of-huge-irrationals
  "The first digit of a huge or tiny value has all of its magnitude."
  (is (close-to? 1.0d0 (guarded-double (tanh (exp 12)))))
  (is (close-to? 1.0d0 (guarded-double (tanh (exp lft:pi)))))
  (is (eql 0.0d0 (guarded-double (/ 1 (expt lft:pi 100000)))))
  (is (close-to? 1.0d0 (guarded-double (/ (expt lft:pi 100001)
                                          (* lft:pi (expt lft:pi 100000)))))))

(test log-of-huge-and-tiny-arguments
  (is (close-to? 4000.0d0 (guarded-double (log (exp 4000)))))
  (is (close-to? -4000.0d0 (guarded-double (log (exp -4000)))))
  (is (close-to? 20000.0d0 (guarded-double (log (exp 20000)))))
  (is (close-to? 69314.71805599453d0 (guarded-double (log (cl:expt 2 100000)))))
  (is (close-to? 69315.81666828320d0 (guarded-double (log (cl:* 3 (cl:expt 2 100000))))))
  (is (close-to? -69315.81666828320d0
                 (guarded-double (log (cl:/ 1 (cl:* 3 (cl:expt 2 100000))))))))

(test print-all-the-digits-of-a-huge-number
  "Subtracting a multiple of log(2) gives the same digits as the kernel, all
870 of them before the decimal point and 20 after it."
  (let ((digits (let ((lft::*exp-rat-limit* 1000))
                  (guarded (decimal-digits (exp 2001) 20)))))
    (is (stringp digits))
    (is (eql 870 (and (stringp digits) (position #\. digits))))
    (is (equal digits (guarded (decimal-digits (lft::%exp-rat 2001) 20))))))
