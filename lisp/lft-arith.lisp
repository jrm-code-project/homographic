;;; -*- Mode: Lisp ; coding: utf-8 -*-

(in-package "LINEAR-FRACTIONAL-TRANSFORMATION")

(defparameter pi (/ (sqrt 10005) ramanujan-pi-stream))
(defparameter 2pi (* pi 2))
(defparameter pi/2 (/ pi 2))
(defparameter pi/3 (/ pi 3))
(defparameter pi/4 (/ pi 4))
(defparameter pi/6 (/ pi 6))
(defparameter pi/8 (/ pi 8))
(defparameter log2 (%log-rat 2))

(defmethod square ((number lft-stream))
  (funcall (make-bilft 1 0 0 0
                       0 0 0 1)
           number
           number))

(defgeneric negative? (number)
  (:documentation "True if NUMBER, a real or an LFT-STREAM, is negative.
Does not terminate for an infinite LFT-STREAM that is exactly zero.")
  (:method ((number real))
    (minusp number))
  (:method ((number lft-stream))
    (lft-stream-minus-p number (constantly t) (constantly nil))))

;;; Comparison.  Two numbers are compared by the sign of their difference,
;;; so comparing equal numbers terminates only if both are exact rationals
;;; or they are the same object.

(macrolet ((define-comparison (name if-same different)
             "Define NAME on every pairing that involves an LFT-STREAM.
Return IF-SAME if LEFT and RIGHT are the same object, else evaluate DIFFERENT."
             `(progn
                ,@(mapcar (lambda (types)
                            (destructuring-bind (left-type right-type) types
                              `(defmethod ,name ((left ,left-type) (right ,right-type))
                                 (if (eq left right) ,if-same ,different))))
                          '((lft-stream lft-stream) (lft-stream real) (real lft-stream))))))
  (define-comparison <2  nil (negative? (- left right)))
  (define-comparison >2  nil (negative? (- right left)))
  (define-comparison <=2 t   (not (negative? (- right left))))
  (define-comparison >=2 t   (not (negative? (- left right))))
  (define-comparison =2  t   (values (zerop (- left right))))
  (define-comparison generic-arithmetic::/=2 nil (not (zerop (- left right))))
  (define-comparison max2 left (if (negative? (- left right)) right left))
  (define-comparison min2 left (if (negative? (- right left)) right left)))

(defmethod abs ((number lft-stream))
  (lft-stream-minus-p number #'negate #'identity))

(defmethod signum ((number lft-stream))
  (lft-stream-minus-p
   number
   (constantly -1)
   (lambda (refined)
     (lft-stream-plus-p refined (constantly 1) (constantly 0)))))

;;; Integer division.  These are discontinuous, so they do not terminate
;;; for an infinite LFT-STREAM that lies exactly on a jump.

(defun divide-with-remainder (number divisor divide)
  "Return the quotient and remainder of NUMBER by DIVISOR.  DIVIDE is the
one-argument integer division function to apply to their ratio."
  (when (zerop divisor)
    (error 'division-by-zero))
  (multiple-value-bind (quotient remainder) (funcall divide (/ number divisor))
    (values quotient (* remainder divisor))))

(defun truncate-lft-stream (lft-stream)
  (multiple-value-bind (integer-part fraction) (lft-stream-truncate lft-stream)
    (values integer-part (if (empty-stream? fraction) 0 fraction))))

(defun floor-lft-stream (lft-stream)
  (multiple-value-bind (integer-part fraction) (truncate-lft-stream lft-stream)
    (if (negative? fraction)
        (values (- integer-part 1) (+ fraction 1))
        (values integer-part fraction))))

(defun ceiling-lft-stream (lft-stream)
  (multiple-value-bind (integer-part fraction) (truncate-lft-stream lft-stream)
    (if (negative? (negate fraction))
        (values (+ integer-part 1) (- fraction 1))
        (values integer-part fraction))))

(defun round-lft-stream (lft-stream)
  "Round to the nearest integer, or to the even one if LFT-STREAM is an
exact rational halfway between two integers."
  (multiple-value-bind (integer-part fraction) (floor-lft-stream (+ lft-stream 1/2))
    ;; A FRACTION of rational 0 means that LFT-STREAM is exactly halfway.
    (if (and (eql fraction 0) (oddp integer-part))
        (values (- integer-part 1) 1/2)
        (values integer-part (- fraction 1/2)))))

(macrolet ((define-integer-division (name kernel)
             `(progn
                (defmethod ,name ((number lft-stream) &optional divisor)
                  (if (null divisor)
                      (,kernel number)
                      (divide-with-remainder number divisor #',name)))
                (defmethod ,name ((number real) &optional divisor)
                  (if (typep divisor 'lft-stream)
                      (divide-with-remainder number divisor #',name)
                      (call-next-method)))))
           (define-remainder (name divide)
             `(progn
                ,@(mapcar (lambda (types)
                            (destructuring-bind (number-type divisor-type) types
                              `(defmethod ,name ((number ,number-type) (divisor ,divisor-type))
                                 (nth-value 1 (,divide number divisor)))))
                          '((lft-stream lft-stream) (lft-stream real) (real lft-stream))))))
  (define-integer-division truncate truncate-lft-stream)
  (define-integer-division floor    floor-lft-stream)
  (define-integer-division ceiling  ceiling-lft-stream)
  (define-integer-division round    round-lft-stream)
  (define-remainder mod floor)
  (define-remainder rem truncate))

(defun call-with-remainder (rat period receiver)
  "Call RECEIVER with an integer K and with RAT - K PERIOD, an LFT-STREAM
whose magnitude is less than PERIOD.  PERIOD is a positive LFT-STREAM, and
RAT must be at least PERIOD, so that K is not zero.  K need not be the
nearest integer to the quotient, so this always terminates."
  (call-with-approximation
   (/ rat period) 2
   (lambda (quotient refined)
     (declare (ignore refined))
     (let ((k (values (round quotient))))
       (funcall receiver k (- rat (* k period)))))))

(defparameter *exp-rat-limit* 10000
  "EXP-RAT subtracts a multiple of log(2) from arguments greater than this,
because the time that %EXP-RAT takes to start grows faster than its
argument.  Below the limit %EXP-RAT is the better choice: it is much faster
at producing all the digits of a large result.")

(defun exp-rat (rat)
  (cond ((minusp rat) (reciprocal (exp-rat (negate rat))))
        ((zerop rat) 1)
        ((> rat *exp-rat-limit*)
         ;; exp(k log(2) + s) = 2^k exp(s)
         (call-with-remainder rat log2
                              (lambda (k remainder)
                                (* (expt 2 k) (exp-lft-stream remainder)))))
        (t (%exp-rat rat))))

;;; EXP, LOG, TAN and ATAN of an LFT-STREAM.
;;;
;;; Split the argument into a rational approximation and a remainder.  The
;;; rational part goes to the fast series for rationals, the remainder is
;;; treated in the same way, and an addition formula combines the two.  The
;;; precision of the approximation doubles each time, so N bits of the
;;; result take only about log2(N) steps.
;;;
;;; The remainder must not be examined before it is needed, or this would
;;; never end.  BOUNDED-LFT-STREAM supplies a bound on it in the meantime.

(defparameter *initial-approximation-bits* 16
  "The precision of the first rational approximation to the argument of a
function of an LFT-STREAM.")

(defun call-with-split-argument (lft-stream n-bits rational-function receiver)
  "If LFT-STREAM is known to be rational, return the value of
RATIONAL-FUNCTION there as an LFT-STREAM.  Otherwise call RECEIVER with

  the value of RATIONAL-FUNCTION at a rational within 2^-N-BITS of LFT-STREAM,
  that rational,
  LFT-STREAM itself, refined."
  (call-with-approximation
   lft-stream n-bits
   (lambda (approximation refined)
     (let ((value (funcall rational-function approximation)))
       (if (exact-constant-value (stream-car refined))
           (->lft-stream value)
           (funcall receiver value approximation refined))))))

(defun exp-lft-stream (lft-stream &optional (n-bits *initial-approximation-bits*))
  "Return the exponential of LFT-STREAM, using exp(r + s) = exp(r) exp(s)."
  (call-with-split-argument
   lft-stream n-bits #'exp-rat
   (lambda (value approximation refined)
     ;; |s| < 2^-n, so exp(s) is within 2^(1-n) of 1.
     (let ((bound (expt 2 (- 1 n-bits))))
       (* value
          (bounded-lft-stream
           (- 1 bound) (+ 1 bound)
           (lambda ()
             (exp-lft-stream (- refined approximation) (* n-bits 2)))))))))

(defmethod exp ((number cl:rational))
  (exp-rat number))

(defmethod exp ((number lft-stream))
  (exp-lft-stream number))

(defun log-rat (rat)
  (cond ((minusp rat) (error "Cannot take the log of a negative number."))
        ((< rat 1) (negate (log-rat (/ 1 rat))))
        ((= rat 1) 0)
        ((< rat 2) (%log-rat rat))
        (t
         ;; log(2^k r) = k log(2) + log(r).  RAT is between 2^(k - 1) and
         ;; 2^(k + 1), so R is between 1/2 and 2.
         (let ((k (cl:- (integer-length (numerator rat))
                        (integer-length (denominator rat)))))
           (let ((r (/ rat (ash 1 k)))
                 (k-log2 (* k log2)))
             ;; R is exactly 1 if RAT is a power of two.  That is outside
             ;; the domain of %LOG-RAT.
             (if (= r 1)
                 k-log2
                 (+ k-log2 (log-rat r))))))))

(defun %log-lft-stream-by-parts (lft-stream n-bits)
  "Return the natural logarithm of LFT-STREAM, which must be greater than
1/2, using log(rs) = log(r) + log(s)."
  (call-with-split-argument
   ;; R is at least 1/4, so these two bits put S within 2^-n of 1.
   lft-stream (+ n-bits 2) #'log-rat
   (lambda (value approximation refined)
     (let ((bound (expt 2 (- 1 n-bits))))
       (+ value
          (bounded-lft-stream
           (- bound) bound
           (lambda ()
             (%log-lft-stream-by-parts (/ refined approximation) (* n-bits 2)))))))))

(defun call-with-binary-exponent (lft-stream receiver)
  "Call RECEIVER with an integer K such that LFT-STREAM/2^K is between 1 and
64, and with the refined stream.  If LFT-STREAM is an exact infinity, K is 0.
LFT-STREAM must be known to be positive."
  (let* ((lft (stream-car lft-stream))
         (a (slot-value lft 'a))
         (b (slot-value lft 'b))
         (c (slot-value lft 'c))
         (d (slot-value lft 'd)))
    (if (exact-infinity? lft)
        (funcall receiver 0 lft-stream)
        (let ((left (ratio-exponent (abs a) (abs c)))
              (right (ratio-exponent (abs b) (abs d))))
          ;; The ratios are within a factor of 4 above these powers of 2.
          (if (and left right
                   (not (zerop a))
                   (not (zerop b))
                   (<= (abs (- left right)) 4))
              (funcall receiver (min left right) lft-stream)
              (call-with-binary-exponent (refine-lft-stream lft-stream) receiver))))))

(defparameter *log-scale-limit* 64
  "LOG-LFT-STREAM takes out a power of 2 if its exponent is at least this.
Otherwise a huge argument would have to be approximated to within a fraction
of 1, which takes far more digits than its logarithm does.")

(defun log-lft-stream (lft-stream)
  "Return the natural logarithm of a positive LFT-STREAM.  Like LOG-RAT,
signal DIVISION-BY-ZERO if the argument is an exact zero."
  (flet ((log-by-parts (refined)
           (call-with-binary-exponent
            refined
            (lambda (exponent refined*)
              (if (< exponent *log-scale-limit*)
                  (%log-lft-stream-by-parts refined* *initial-approximation-bits*)
                  (+ (* exponent log2)
                     (%log-lft-stream-by-parts (/ refined* (ash 1 exponent))
                                               *initial-approximation-bits*)))))))
    (lft-stream-minus-p
     lft-stream
     (lambda (refined)
       ;; An exact infinity has no particular sign.
       (if (exact-infinity? (stream-car refined))
           (error 'division-by-zero)
           (error "Cannot take the log of a negative number.")))
     (lambda (refined)
       (lft-stream-split
        refined 1/2 1
        (lambda (refined*)
          (negate (log-by-parts (reciprocal refined*))))
        #'log-by-parts)))))

(defmethod log ((number cl:rational) &optional base)
  (if base
      (log-base number base)
      (log-rat number)))

(defmethod log ((number lft-stream) &optional base)
  (if base
      (log-base number base)
      (log-lft-stream number)))

(defmethod log ((number float) &optional base)
  (if (typep base 'lft-stream)
      (log-base (rational number) base)
      (call-next-method)))

(defun integer-root (n degree)
  "Return the largest integer whose power DEGREE is at most N, using
Newton's method from above.  N and DEGREE must be positive integers."
  (check-type n (integer 1))
  (check-type degree (integer 1))
  (let next ((guess (ash 1 (cl:ceiling (integer-length n) degree))))
    (let ((better (cl:floor (+ (* (- degree 1) guess)
                               (cl:floor n (cl:expt guess (- degree 1))))
                            degree)))
      (if (< better guess)
          (next better)
          guess))))

(defun exact-root (rat degree)
  "Return the root of the positive rational RAT of the given DEGREE if it
is rational, otherwise NIL."
  (cond ((= rat 1) 1)
        ;; The root would have to be less than 2.
        ((<= (integer-length (max (numerator rat) (denominator rat))) degree) nil)
        (t (let ((root (/ (integer-root (numerator rat) degree)
                          (integer-root (denominator rat) degree))))
             (and (= (cl:expt root degree) rat) root)))))

(defun rat-pow (base exponent)
  "Return BASE raised to EXPONENT, both rational.  BASE must not be negative
unless EXPONENT is an integer.
The integer part of EXPONENT is handled exactly, so that only a power
between 0 and 1 has to be approximated.  A rational result is an integer
power or a finite LFT-STREAM, because the decimal digits of an infinite
stream with a rational value might never settle."
  (check-type base (cl:rational cl:* cl:*))
  (check-type exponent (cl:rational cl:* cl:*))
  (cond ((zerop base) (cond ((minusp exponent) (error 'division-by-zero))
                            ((zerop exponent) 1) ;; ?
                            (t 0)))
        ((typep exponent 'integer) (cl:expt base exponent))
        ((minusp base)
         (error "Cannot raise a negative number to a power that is not an integer."))
        ((= base 1) 1)
        ((exact-root base (denominator exponent))
         (->lft-stream (cl:expt (exact-root base (denominator exponent))
                                (numerator exponent))))
        ((< base 1) (reciprocal (rat-pow (reciprocal base) exponent)))
        (t (multiple-value-bind (integer-part fraction) (floor exponent)
             (* (cl:expt base integer-part)
                ;; %RAT-POW converges slowly unless BASE is small.
                (if (<= base 2)
                    (%rat-pow base fraction)
                    (exp-lft-stream (* fraction (log-rat base)))))))))

(defmethod expt ((base cl:rational) (exponent single-float))
  (rat-pow base (rational exponent)))

(defmethod expt ((base cl:rational) (exponent double-float))
  (rat-pow base (rational exponent)))

(defmethod expt ((base cl:rational) (exponent cl:rational))
  (rat-pow base exponent))

(defmethod expt ((base single-float) (exponent cl:rational))
  (rat-pow (rational base) exponent))

(defmethod expt ((base double-float) (exponent cl:rational))
  (rat-pow (rational base) exponent))

(defmethod expt ((base lft-stream) (exponent cl:rational))
  (if (zerop base)
      (expt 0 exponent)
      (exp-lft-stream (funcall (lft-multiply-by-rat exponent) (log base)))))

(defmethod expt ((base lft-stream) (exponent single-float))
  (expt base (rationalize exponent)))

(defmethod expt ((base lft-stream) (exponent double-float))
  (expt base (rationalize exponent)))

(defmethod expt (base (exponent lft-stream))
  (exp-lft-stream (* (log base) exponent)))

(defmethod expt ((base lft-stream) (exponent lft-stream))
  (if (zerop base)
      (expt 0 exponent)
      (call-next-method)))

(defmethod expt ((base float) (exponent lft-stream))
  (expt (rational base) exponent))

(defmethod expt ((base (eql 0)) (exponent lft-stream))
  (lft-stream-plus-p
   exponent
   (lambda (exponent*)
     (declare (ignore exponent*))
     0)
   (lambda (exponent*)
     (declare (ignore exponent*))
     (lft-stream-minus-p
      exponent*
      (lambda (exponent**)
        (declare (ignore exponent**))
        (error 'division-by-zero))
      (lambda (exponent**)
        (declare (ignore exponent**))
        1))))) ;; 0^0 = 1 ?

(defmethod expt ((base (eql 1)) (exponent lft-stream))
  1)

(defgeneric cbrt (number)
  (:documentation "Return the real cube root of NUMBER as an LFT-STREAM, or as 0.")
  (:method ((number real))
    (if (minusp number)
        (negate (cbrt (- number)))
        (rat-pow (rational number) 1/3)))
  (:method ((number lft-stream))
    (if (negative? number)
        (negate (cbrt (negate number)))
        (expt number 1/3))))

(defun sqrt-lft-stream (lft-stream)
  "Return the square root of a non-negative LFT-STREAM.

%SQRT-LFT-STREAM defines its result in terms of itself.  Far from 1 it
needs more of its own output than it has produced so far and recurses
without end, so scale the argument by powers of 4 to bring it near 1.

Any argument from 1/3 to 5 will do, so the limits can overlap."
  (lft-stream-split
   lft-stream 2/5 1/2
   (lambda (refined)
     (if (eql (exact-constant-value (stream-car refined)) 0)
         (->lft-stream 0)
         (/ (sqrt-lft-stream (* refined 4)) 2)))
   (lambda (refined)
     (lft-stream-split
      refined 3 4
      #'%sqrt-lft-stream
      (lambda (refined*)
        (* (sqrt-lft-stream (/ refined* 4)) 2))))))

(defmethod sqrt ((number lft-stream))
  (lft-stream-minus-p
   number
   (lambda (refined)
     (declare (ignore refined))
     (error "Cannot take the square root of a negative number."))
   #'sqrt-lft-stream))

(defparameter *tan-rat-limit* 200
  "TAN-RAT subtracts a multiple of pi from arguments greater than this,
because the time that %RAT-TAN takes to start grows faster than its
argument.")

(defun tan-rat (rat)
  (cond ((< rat 0) (negate (tan-rat (- rat))))
        ((zerop rat) 0)
        ((<= rat *tan-rat-limit*) (%rat-tan rat))
        (t (call-with-remainder rat pi
                                (lambda (k remainder)
                                  (declare (ignore k))
                                  (tan-lft-stream remainder))))))

(defun tan-lft-stream (lft-stream &optional (n-bits *initial-approximation-bits*))
  "Return the tangent of LFT-STREAM, using
tan(r + s) = (tan(r) + tan(s))/(1 - tan(r) tan(s))."
  (call-with-split-argument
   lft-stream n-bits #'tan-rat
   (lambda (value approximation refined)
     (let ((bound (expt 2 (- 1 n-bits))))
       (funcall (make-bilft 0  1 1 0
                            -1 0 0 1)
                value
                (bounded-lft-stream
                 (- bound) bound
                 (lambda ()
                   (tan-lft-stream (- refined approximation) (* n-bits 2)))))))))

(defmethod tan ((theta cl:rational))
  (tan-rat theta))

(defmethod tan ((theta lft-stream))
  (tan-lft-stream theta))

;;; Only rationals and LFT-STREAMs are handled here.  Other numbers use
;;; the methods in GENERIC-ARITHMETIC.

(defun cos-from-tan-half (theta)
  (let ((tan-half-x (tan (/ theta 2))))
    (funcall (make-bilft -1 0 0 1
                         1 0 0 1) ; => #<BILFT (-xy + 1)/(xy + 1)>
             tan-half-x
             tan-half-x)))

(defmethod cos ((theta cl:rational))
  (cos-from-tan-half theta))

(defmethod cos ((theta lft-stream))
  (cos-from-tan-half theta))

(defun sin-from-tan-half (theta)
  (let ((tan-half-x (tan (/ theta 2))))
    (funcall (make-bilft 0 1 1 0
                         1 0 0 1) ; => #<BILFT (x + y)/(xy + 1)>
             tan-half-x
             tan-half-x)))

(defmethod sin ((theta cl:rational))
  (sin-from-tan-half theta))

(defmethod sin ((theta lft-stream))
  (sin-from-tan-half theta))

(defun atan-rat (y x)
  (cond ((minusp y) (negate (atan-rat (- y) x)))
        ((minusp x) (- pi (atan-rat y (- x))))
        ;; %RAT-ATAN's domain excludes 0 (it is only valid for the
        ;; open-below ratio (0, 1]); handle Y = 0 directly instead of
        ;; dividing by X.
        ((zerop y) 0)
        ((> y x) (- pi/2 (atan-rat x y)))
        (t (%rat-atan (/ y x)))))

(defun %atan-lft-stream-by-parts (lft-stream n-bits)
  "Return the arctangent of LFT-STREAM, between -pi/2 and pi/2, using
atan(x) = atan(r) + atan((x - r)/(1 + rx))."
  (call-with-split-argument
   lft-stream n-bits (lambda (rat) (atan-rat rat 1))
   (lambda (value approximation refined)
     (let ((bound (expt 2 (- 1 n-bits))))
       (+ value
          (bounded-lft-stream
           (- bound) bound
           (lambda ()
             (%atan-lft-stream-by-parts
              (funcall (make-lft 1             (- approximation)
                                 approximation 1)
                       refined)
              (* n-bits 2)))))))))

(defun %atan-lft-stream-principal (lft-stream)
  "Return the arctangent of LFT-STREAM, between -pi/2 and pi/2.

LFT-STREAM may be infinite, and then it cannot be approximated, so use
the reciprocal unless LFT-STREAM is small.  An infinity counts as positive."
  (flet ((by-parts (stream)
           (%atan-lft-stream-by-parts stream *initial-approximation-bits*)))
    (lft-stream-split
     lft-stream 2 4
     (lambda (refined)
       (lft-stream-split
        refined -4 -2
        (lambda (refined*)
          (- (negate pi/2) (by-parts (reciprocal refined*))))
        #'by-parts))
     (lambda (refined)
       (- pi/2 (by-parts (reciprocal refined)))))))

(defun atan-lft-stream (y x)
  "Return the angle of the point (X, Y).  X and Y are rationals or
LFT-STREAMs, at least one of them an LFT-STREAM.

Use whichever of X > 0, Y > 0 and Y < 0 is known first.  Any one of them
is enough, so an irrational coordinate that is exactly zero does no harm,
except on the negative x axis, where the angle jumps from pi to -pi."
  (flet ((atan-quotient (left right)
           (%atan-lft-stream-principal (/ left right)))
         (known? (predicate lft-stream)
           (funcall predicate (stream-car lft-stream)
                    (constantly t) (constantly nil) (constantly nil)))
         (exact-zero? (lft-stream)
           (eql 0 (exact-constant-value (stream-car lft-stream)))))
    (if (and (typep x 'cl:rational) (plusp x))
        (atan-quotient y x)
        (let next ((y (->lft-stream y))
                   (x (->lft-stream x)))
          (cond ((known? #'lft-plus-p x) (atan-quotient y x))
                ((known? #'lft-plus-p y) (- pi/2 (atan-quotient x y)))
                ((known? #'lft-minus-p y) (- (negate pi/2) (atan-quotient x y)))
                ((and (exact-zero? y) (known? #'lft-minus-p x)) pi)
                ((and (exact-zero? y) (exact-zero? x)) 0)
                (t (next (refine-lft-stream y) (refine-lft-stream x))))))))

(defmethod atan ((y lft-stream) &optional (x 1))
  (etypecase x
    (lft-stream (atan-lft-stream y x))
    (single-float (atan-lft-stream y (rational x)))
    (double-float (atan-lft-stream y (rational x)))
    (cl:rational (atan-lft-stream y x))))

(defmethod atan ((y single-float) &optional (x 1))
  (etypecase x
    (lft-stream (atan-lft-stream (rational y) x))
    (single-float (atan-rat (rational y) (rational x)))
    (double-float (atan-rat (rational y) (rational x)))
    (cl:rational (atan-rat (rational y) x))))

(defmethod atan ((y double-float) &optional (x 1))
  (etypecase x
    (lft-stream (atan-lft-stream (rational y) x))
    (single-float (atan-rat (rational y) (rational x)))
    (double-float (atan-rat (rational y) (rational x)))
    (cl:rational (atan-rat (rational y) x))))

(defmethod atan ((y cl:rational) &optional (x 1))
  (etypecase x
    (lft-stream (atan-lft-stream y x))
    (single-float (atan-rat y (rational x)))
    (double-float (atan-rat y (rational x)))
    (cl:rational (atan-rat y x))))

(defun atan-sqrt-rat (rat)
  "Return the arctangent of the square root of the positive rational RAT.
This needs only one irrational multiplication, so it is much faster than
taking the ATAN of an irrational LFT-STREAM."
  (check-type rat (cl:rational (0) cl:*))
  (if (> rat 1)
      (- pi/2 (atan-sqrt-rat (reciprocal rat)))
      (* (sqrt rat) (%atan-quotient rat))))

(defun arccos-rat (rational)
  "Return the arccosine of RATIONAL, as acos(x) = atan(sqrt((1 - x^2)/x^2))
for x > 0."
  (cond ((> (abs rational) 1)
         (error "Cannot take the arccosine of a number outside [-1, 1]."))
        ((minusp rational) (- pi (arccos-rat (- rational))))
        ((zerop rational) pi/2)
        ((= rational 1) 0)
        (t (let ((square (square rational)))
             (atan-sqrt-rat (/ (- 1 square) square))))))

(defun arccos-lft-stream (lft-stream)
  (atan
   (sqrt
    (funcall
     (make-bilft -1 0 0 1
                 0  0 0 1) ; => 1 - x^2
     lft-stream
     lft-stream))
   lft-stream))

(defmethod acos ((x cl:rational))
  (arccos-rat x))

(defmethod acos ((x lft-stream))
  (arccos-lft-stream x))

(defun arcsin-rat (rational)
  "Return the arcsine of RATIONAL, as asin(x) = atan(sqrt(x^2/(1 - x^2)))
for x > 0."
  (cond ((> (abs rational) 1)
         (error "Cannot take the arcsine of a number outside [-1, 1]."))
        ((minusp rational) (negate (arcsin-rat (- rational))))
        ((zerop rational) 0)
        ((= rational 1) pi/2)
        (t (let ((square (square rational)))
             (atan-sqrt-rat (/ square (- 1 square)))))))

(defun arcsin-lft-stream (lft-stream)
  (atan
   lft-stream
   (sqrt
    (funcall (make-bilft -1 0 0 1
                         0  0 0 1) ; => 1 - x^2
             lft-stream
             lft-stream))))

(defmethod asin ((x cl:rational))
  (arcsin-rat x))

(defmethod asin ((x lft-stream))
  (arcsin-lft-stream x))

(defun log-base (number base)
  (/ (etypecase number
        ((or integer cl:rational) (log-rat number))
        (lft-stream (log-lft-stream number)))
      (etypecase base
        ((or integer cl:rational) (log-rat base))
        ((or single-float double-float) (log-rat (rational base)))
        (lft-stream (log-lft-stream base)))))

(defun hyperbolic-function (bilft x)
  (let ((exp (exp x)))
    (funcall bilft exp exp)))

;;; These need methods on CL:RATIONAL.  With only a default method, the
;;; GENERIC-ARITHMETIC method on NUMBER would take rationals and return
;;; floats.
(macrolet ((define-hyperbolic (name &rest coefficients)
             `(progn
                (defmethod ,name ((x cl:rational))
                  (hyperbolic-function (make-bilft ,@coefficients) x))
                (defmethod ,name ((x lft-stream))
                  (hyperbolic-function (make-bilft ,@coefficients) x)))))

  (define-hyperbolic sinh
    1 0 0 -1
    0 1 1  0) ; => #<BILFT (xy - 1)/(x + y)>

  (define-hyperbolic cosh
    1 0 0 1
    0 1 1 0) ; => #<BILFT (xy + 1)/(x + y)>

  (define-hyperbolic tanh
    1 0 0 -1
    1 0 0  1)) ; => #<BILFT (xy - 1)/(xy + 1)>

(defmethod coth (x)
  (reciprocal (tanh x)))

(defmethod sech (x)
  (reciprocal (cosh x)))

(defmethod csch (x)
  (reciprocal (sinh x)))

(defun asinh-lft-stream (lft-stream)
  (log-lft-stream
   (+ lft-stream
       (sqrt
        (funcall (make-bilft 1 0 0 1
                             0 0 0 1)
                 lft-stream
                 lft-stream)))))

(defun asinh-rat (rat)
  (log-lft-stream
   (+ rat
       (sqrt (+ (* rat rat) 1)))))

(defmethod asinh ((number cl:rational))
  (asinh-rat number))

(defmethod asinh ((number single-float))
  (asinh-rat (rational number)))

(defmethod asinh ((number double-float))
  (asinh-rat (rational number)))

(defmethod asinh ((number lft-stream))
  (asinh-lft-stream number))

(defun acosh-lft-stream (lft-stream)
  (log-lft-stream
   (+ lft-stream
       (sqrt
        (funcall (make-bilft 1 0 0 -1
                             0 0 0 1)
                 lft-stream
                 lft-stream)))))

(defun acosh-rat (rat)
  (log-lft-stream
   (+ rat
       (sqrt (- (* rat rat) 1)))))

(defmethod acosh ((number cl:rational))
  (acosh-rat number))

(defmethod acosh ((number single-float))
  (acosh-rat (rational number)))

(defmethod acosh ((number double-float))
  (acosh-rat (rational number)))

(defmethod acosh ((number lft-stream))
  (acosh-lft-stream number))

(defun atanh-lft-stream (lft-stream)
  (if (zerop (- 1 (square lft-stream)))
      (error 'division-by-zero)
      (funcall (lft-multiply-by-rat 1/2)
               (log-lft-stream
                (funcall lft-sign-infinity lft-stream)))))

(defun atanh-rat (rat)
  (if (= (abs rat) 1)
      (error 'division-by-zero)
      (funcall (lft-multiply-by-rat 1/2)
               (log (funcall lft-sign-infinity rat)))))

(defmethod atanh ((number cl:rational))
  (atanh-rat number))

(defmethod atanh ((number single-float))
  (atanh-rat (rational number)))

(defmethod atanh ((number double-float))
  (atanh-rat (rational number)))

(defmethod atanh ((number lft-stream))
  (atanh-lft-stream number))

;;;

(defparameter pythagoras (sqrt 2))
(defparameter theodorus (sqrt 3))
(defparameter sqrt-five (sqrt 5))

;; (defun approximate-zeta-three (nterms)
;;   (flet ((f (k)
;;             (* (expt -1 k)
;;                (/ (* (expt (factorial (+ (* 2 k) 1)) 3)
;;                      (expt (factorial (* 2 k)) 3)
;;                      (expt (factorial k) 3)
;;                      (+ (* 126392 k k k k k)
;;                         (* 412708 k k k k)
;;                         (* 531578 k k k)
;;                         (* 336367 k k)
;;                         (* 104000 k)
;;                         12463))
;;                   (* (factorial (+ (* 3 k) 2))
;;                      (expt (factorial (+ 4 k) 3)) 3))))))
;;     (/ (big-sigma #'f 0 nterms) 24)))

;; (defparameter apéry (limit-stream->cf-stream (stream-map #'approximate-zeta-three (integers))))
