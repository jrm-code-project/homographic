;;; -*- Lisp -*-

;;; The algorithms implemented here were developed by Peter Potts in
;;; his doctoral thesis.

(in-package "LINEAR-FRACTIONAL-TRANSFORMATION")

(eval-when (:compile-toplevel :load-toplevel :execute)
(defclass lft-stream (stream::stream)
  ())

(defmacro cons-lft-stream (lft tail)
  `(make-instance 'lft-stream
                  :car ,lft
                  :delayed-cdr (delay ,tail)))

(defmacro delay-lft-stream (lft-stream)
  `(cons-lft-stream lft-identity ,lft-stream))

)

(defun show-lft-stream (lft-stream &optional (length 5))
  (do ((lft-stream lft-stream (stream-cdr lft-stream))
       (count 0 (+ count 1)))
      ((or (empty-stream? lft-stream) (>= count length))
       (unless (empty-stream? lft-stream)
         (format t "   ..."))
       (format t "}"))
    (format t "~:[   ~;{~]~s~%" (zerop count) (stream-car lft-stream))))

(defun lft-stream-map (f stream) ;; ugh.
  (if (empty-stream? stream)
      the-empty-stream
      (cons-lft-stream (funcall f (stream-car stream))
                       (lft-stream-map f (stream-cdr stream)))))

(defun circular-lft-stream (lft)
  (let ((stream nil))
    (setq stream (cons-lft-stream lft stream))
    stream))

(defparameter phi (circular-lft-stream (make-lft 1 1
                                                 1 0)))

(defparameter sqrt-two (circular-lft-stream (make-lft 1 2
                                                      1 1)))

(defmethod funcall-lft (lft (arg lft-stream))
  ;; (cons-lft-stream lft arg)
  (make-instance 'lft-stream
                 :car (funcall lft (stream-car arg))
                 :delayed-cdr (stream-delayed-cdr arg)))

(defmethod add2 ((left cl:rational) (right lft-stream))
  (funcall (lft-add-rat left) right))

(defmethod add2 ((left lft-stream) (right cl:rational))
  (funcall (lft-add-rat right) left))

(defmethod multiply2 ((left cl:rational) (right lft-stream))
  (funcall (lft-multiply-by-rat left) right))

(defmethod multiply2 ((left lft-stream) (right cl:rational))
  (funcall (lft-multiply-by-rat right) left))

;;; A float is taken at its exact value, and the result is an LFT-STREAM.
;;; DIVIDE2 needs its own method because the default one multiplies by the
;;; reciprocal, and the reciprocal of a float is rounded.
(macrolet ((define-float-methods (float-type)
             `(progn
                (defmethod add2 ((left ,float-type) (right lft-stream))
                  (add2 (rational left) right))
                (defmethod add2 ((left lft-stream) (right ,float-type))
                  (add2 left (rational right)))
                (defmethod multiply2 ((left ,float-type) (right lft-stream))
                  (multiply2 (rational left) right))
                (defmethod multiply2 ((left lft-stream) (right ,float-type))
                  (multiply2 left (rational right)))
                (defmethod divide2 ((left lft-stream) (right ,float-type))
                  (divide2 left (rational right))))))
  (define-float-methods single-float)
  (define-float-methods double-float))

(defmethod negate ((object lft-stream))
  (funcall lft-negate object))

(defmethod reciprocal ((object lft-stream))
  (funcall lft-reciprocal object))

(defun refine-lft-stream (lft-stream)
  "Absorb the next term of LFT-STREAM into its first term.  If there are
no more terms, substitute x = infinity, which makes the first term the
constant LFT (ax + a)/(cx + c).  Refining that again leaves it unchanged,
so it is safe to refine an exhausted stream any number of times."
  (let ((tail (stream-cdr lft-stream)))
    (if (empty-stream? tail)
        (make-instance 'lft-stream
                       ;; The same substitution as in REFINE-LEFT and REFINE-RIGHT.
                       :car (funcall (stream-car lft-stream) (make-lft 1 1
                                                                       0 0))
                       :delayed-cdr (delay the-empty-stream))
        (make-instance 'lft-stream
                       :car (funcall (stream-car lft-stream) (stream-car tail))
                       :delayed-cdr (stream-delayed-cdr tail)))))

(defun lft-stream-greater-than-rat (lft-stream rat receive-true receive-false)
  (lft-greater-than-rat
   (stream-car lft-stream) rat
   (lambda () (funcall receive-true lft-stream))
   (lambda () (funcall receive-false lft-stream))
   (lambda () (lft-stream-greater-than-rat (refine-lft-stream lft-stream) rat receive-true receive-false))))

(defun lft-stream-less-than-rat (lft-stream rat receive-true receive-false)
  (lft-less-than-rat
   (stream-car lft-stream) rat
   (lambda () (funcall receive-true lft-stream))
   (lambda () (funcall receive-false lft-stream))
   (lambda () (lft-stream-less-than-rat (refine-lft-stream lft-stream) rat receive-true receive-false))))

(defun lft-stream-split (lft-stream low high receive-below receive-above)
  "Call RECEIVE-BELOW if LFT-STREAM is found to be less than HIGH, or
RECEIVE-ABOVE if it is found to be greater than LOW, whichever is known
first.  Either may be called for a value between LOW and HIGH.

Unlike a comparison with a single number, this always terminates, so use
it to choose between methods that are both valid from LOW to HIGH."
  (check-type low cl:rational)
  (check-type high cl:rational)
  (flet ((below () (funcall receive-below lft-stream))
         (above () (funcall receive-above lft-stream)))
    (lft-less-than-rat
     (stream-car lft-stream) high
     #'below
     #'above
     (lambda ()
       (lft-greater-than-rat
        (stream-car lft-stream) low
        #'above
        #'below
        (lambda ()
          (lft-stream-split (refine-lft-stream lft-stream) low high
                            receive-below receive-above)))))))

(defun lft-stream-minus-p (lft-stream receive-true receive-false)
  (lft-minus-p
   (stream-car lft-stream)
   (lambda () (funcall receive-true lft-stream))
   (lambda () (funcall receive-false lft-stream))
   (lambda () (lft-stream-minus-p (refine-lft-stream lft-stream) receive-true receive-false))))

(defun lft-stream-plus-p (lft-stream receive-true receive-false)
  (lft-plus-p
   (stream-car lft-stream)
   (lambda () (funcall receive-true lft-stream))
   (lambda () (funcall receive-false lft-stream))
   (lambda () (lft-stream-plus-p (refine-lft-stream lft-stream) receive-true receive-false))))

(defun lft-stream-non-negative-p (lft-stream receive-true receive-false)
  (lft-non-negative-p
   (stream-car lft-stream)
   (lambda () (funcall receive-true lft-stream))
   (lambda () (funcall receive-false lft-stream))
   (lambda () (lft-stream-non-negative-p (refine-lft-stream lft-stream) receive-true receive-false))))

(defun lft-stream-truncate (lft-stream)
  "Return the integer part of LFT-STREAM and, as a second value, the
fractional part, which is THE-EMPTY-STREAM if it is known to be zero."
  (lft-truncate
   (stream-car lft-stream)
   (lambda (integer-part fractional-part)
     (values integer-part
             (lft-zero-p fractional-part
                         (lambda () the-empty-stream)
                         (lambda () (make-instance 'lft-stream
                                                   :car fractional-part
                                                   :delayed-cdr (stream-delayed-cdr lft-stream)))
                         (lambda () (make-instance 'lft-stream
                                                   :car fractional-part
                                                   :delayed-cdr (stream-delayed-cdr lft-stream))))))
   (lambda ()
     ;; Refining an exact infinity would go on forever.
     (if (exact-infinity? (stream-car lft-stream))
         (error 'division-by-zero)
         (lft-stream-truncate (refine-lft-stream lft-stream))))))

(defun lft-stream-zero-p (lft-stream)
  (lft-zero-p (stream-car lft-stream)
              (lambda () (values t lft-stream))
              (lambda () (values nil lft-stream))
              (lambda () (lft-stream-zero-p (refine-lft-stream lft-stream)))))

(defmethod zerop ((number lft-stream))
  (lft-stream-zero-p number))

(defun lft-stream->radix-stream (lft-stream radix)
  (if (empty-stream? lft-stream)
      the-empty-stream
      (multiple-value-bind (integer-part fractional-part) (lft-stream-truncate lft-stream)
        (cons-stream integer-part
                     (if (empty-stream? fractional-part)
                         the-empty-stream
                         (lft-stream->radix-stream (* fractional-part radix) radix))))))

(defvar *print-lft-stream-length* 20)

(defun print-lft-stream-as-decimal (lft-stream cl:stream)
  (labels ((print-digits (digit-stream count)
             (unless (empty-stream? digit-stream)
               (format cl:stream "~d~@[.~]" (abs (stream-car digit-stream)) (zerop count))
               (if (> count *print-lft-stream-length*)
                   (format cl:stream "...")
                   (print-digits (stream-cdr digit-stream) (+ count 1))))))
    (print-digits
     (lft-stream->radix-stream
      (lft-stream-minus-p
       lft-stream
       (lambda (refined)
         (format cl:stream "-")
         (negate refined))
       #'identity)
      10)
     0)))

(defvar *print-lft-stream-as-decimal* t)

(defmethod print-object ((object lft-stream) cl:stream)
  (print-unreadable-object (object cl:stream :type t)
    (when *print-lft-stream-as-decimal*
      (print-lft-stream-as-decimal object cl:stream))))

(defparameter lft-digit-low
  (if (boundp 'lft-digit-low)
      lft-digit-low
      (make-lft 1 0
                1 2)))

(defun lft-digit-low (object)
  (funcall lft-digit-low object))

(defparameter lft-digit-high
  (if (boundp 'lft-digit-high)
      lft-digit-high
      (make-lft 2 1
                0 1)))

(defun lft-digit-high (object)
  (funcall lft-digit-high object))

(defparameter lft-digit-zero
  (if (boundp 'lft-digit-zero)
      lft-digit-zero
      (make-lft 3 1
                1 3)))

(defun lft-digit-zero (object)
  (funcall lft-digit-zero object))

(defun try-decompose-digit (lft if-success if-failure)
  (let ((value (exact-constant-value lft)))
    (if value
        ;; LFT (or BILFT, for binary-expression.lisp) is already an
        ;; exact, input-independent constant (see EXACT-CONSTANT-VALUE
        ;; in lft.lisp). DECOMPOSE-RANGE?'s bracket checks can never
        ;; succeed on a degenerate object like this -- its "range" has
        ;; collapsed to a single point -- which would otherwise force
        ;; endless, fruitless refinement (REFINE-LFT-STREAM/
        ;; REFINE-DISJOINT have nothing left to refine). Classify the
        ;; point directly against the digit buckets' boundaries
        ;; instead: LFT-DIGIT-LOW covers [0, 1), LFT-DIGIT-HIGH covers
        ;; [1, infinity).
        (if (minusp value)
            (funcall if-failure)
            (multiple-value-bind (left right)
                (decompose (if (>= value 1) lft-digit-high lft-digit-low) lft)
              (funcall if-success left right)))
        (decompose-range?
         lft-digit-high lft
         if-success
         (lambda ()
           (decompose-range?
            lft-digit-low lft
            if-success
            (lambda ()
              (decompose-range?
               lft-digit-zero lft
               if-success
               if-failure))))))))

(defun lft-stream-decompose-digit (lft-stream)
  (try-decompose-digit
   (stream-car lft-stream)
   (lambda (digit remainder)
     (values digit (make-instance 'lft-stream
                                  :car remainder
                                  :delayed-cdr (stream-delayed-cdr lft-stream))))
   (lambda ()
     (lft-stream-decompose-digit (refine-lft-stream lft-stream)))))

(defun infinite-lft-stream ()
  "Return a finite LFT-STREAM whose value is exactly infinity."
  (cons-lft-stream lft-identity the-empty-stream))

(defun lft-stream->lft-digit-stream (lft-stream)
  (let ((value (exact-constant-value (stream-car lft-stream))))
    (if value
        ;; See BINARY-EXPRESSION->LFT-DIGIT-STREAM's identical special
        ;; case: once the stream's current LFT is already an exact
        ;; constant (REFINE-LFT-STREAM has substituted x = infinity
        ;; into the final term of an exhausted, exact-rational
        ;; stream), emit it via the ordinary terminating rational-
        ;; stream constructor rather than cycling between
        ;; LFT-DIGIT-HIGH/LFT-DIGIT-LOW forever.
        (->lft-stream value)
        (if (exact-infinity? (stream-car lft-stream))
            (infinite-lft-stream)
            (multiple-value-bind (digit remainder) (lft-stream-decompose-digit lft-stream)
              (cons-lft-stream digit (lft-stream->lft-digit-stream remainder)))))))

(defparameter lft-sign-infinity
  (if (boundp 'lft-sign-infinity)
      lft-sign-infinity
      (make-lft 1  1
                -1 1)))

(defun lft-sign-infinity (object)
  (funcall lft-sign-infinity object))

(defparameter lft-sign-negative
  (if (boundp 'lft-sign-negative)
      lft-sign-negative
      (make-lft 0 -1
                1  0)))

(defun lft-sign-negative (object)
  (funcall lft-sign-negative object))

(defparameter lft-sign-positive
  (if (boundp 'lft-sign-positive)
      lft-sign-positive
      (make-lft 1 0
                0 1)))

(defun lft-sign-positive (object)
  (funcall lft-sign-positive object))

(defparameter lft-sign-zero
  (if (boundp 'lft-sign-zero)
      lft-sign-zero
      (make-lft 1 -1
                1  1)))

(defun lft-sign-zero (object)
  (funcall lft-sign-zero object))

(defparameter constant-inverses
  (mapcar (lambda (lft) (cons lft (inverse-lft lft)))
          (list lft-digit-low lft-digit-high lft-digit-zero
                lft-sign-positive lft-sign-negative lft-sign-zero lft-sign-infinity))
  "An alist from the digit and sign LFTs to their inverses.  Every attempt
to emit a digit needs these.")

(defun decompose (left composed)
  "Return LEFT and the object that LEFT must be composed with to give COMPOSED."
  (values left (funcall (or (cdr (assoc left constant-inverses :test #'eq))
                            (inverse-lft left))
                        composed)))

(defun decompose-range? (left composed if-success if-failure)
  (multiple-value-bind (left right) (decompose left composed)
    (if (range? right)
        (funcall if-success left right)
        (funcall if-failure))))

(defun try-decompose-sign (lft if-success if-failure)
  (let ((value (exact-constant-value lft)))
    (if value
        ;; See TRY-DECOMPOSE-DIGIT's identical special case: LFT (or
        ;; BILFT) is already an exact, input-independent constant.
        ;; LFT-SIGN-POSITIVE covers [0, infinity), LFT-SIGN-NEGATIVE
        ;; covers (-infinity, 0).
        (multiple-value-bind (left right)
            (decompose (if (>= value 0) lft-sign-positive lft-sign-negative) lft)
          (funcall if-success left right))
        (decompose-range?
         lft-sign-positive lft
         if-success
         (lambda ()
           (decompose-range?
            lft-sign-negative lft
            if-success
            (lambda ()
              (decompose-range?
               lft-sign-zero lft
               if-success
               (lambda ()
                 (decompose-range?
                  lft-sign-infinity lft
                  if-success
                  if-failure))))))))))

(defun lft-stream-decompose-sign (lft-stream)
  (try-decompose-sign
   (stream-car lft-stream)
   (lambda (sign remainder)
     (values sign (make-instance 'lft-stream
                                 :car remainder
                                 :delayed-cdr (stream-delayed-cdr lft-stream))))
   (lambda ()
     (lft-stream-decompose-sign (refine-lft-stream lft-stream)))))

(defun canonicalize-lft-stream (lft-stream)
  (multiple-value-bind (sign remainder) (lft-stream-decompose-sign lft-stream)
    (cons-lft-stream sign (lft-stream->lft-digit-stream remainder))))

(defun lft-stream->double (lft-stream)
  (lft->double
   (stream-car lft-stream)
   #'identity
   (lambda ()
     ;; Refining an exact infinity would go on forever.
     (if (exact-infinity? (stream-car lft-stream))
         (error 'division-by-zero)
         (lft-stream->double (refine-lft-stream lft-stream))))))

(defun %rat->lft-stream (numerator denominator)
  "Return the finite LFT-STREAM for NUMERATOR/DENOMINATOR.  DENOMINATOR must be positive."
  ;; FLOOR, not TRUNCATE: the remainder must not be negative, because
  ;; every tail of an LFT-STREAM must lie in [0, infinity].
  (multiple-value-bind (integer-part remainder) (floor numerator denominator)
    (cons-lft-stream (make-lft integer-part 1
                               1 0)
                     (if (zerop remainder)
                         the-empty-stream
                         (%rat->lft-stream denominator remainder)))))

(defun call-with-approximation (lft-stream n-bits receiver)
  "Call RECEIVER with a rational that differs from LFT-STREAM by less than
2^-N-BITS, and with the refined stream.  The approximation is exact if
LFT-STREAM is known to be rational.  Signal DIVISION-BY-ZERO if it is
infinite."
  (let* ((lft (stream-car lft-stream))
         (value (exact-constant-value lft))
         (scale (ash 1 (+ n-bits 1))))
    (if value
        (funcall receiver value lft-stream)
        (let ((a (slot-value lft 'a))
              (b (slot-value lft 'b))
              (c (slot-value lft 'c))
              (d (slot-value lft 'd)))
          (cond ((exact-infinity? lft) (error 'division-by-zero))
                ;; The value lies between a/c and b/d.
                ((and (plusp c)
                      (plusp d)
                      (< (* (abs (- (* a d) (* b c))) scale) (* c d)))
                 (funcall receiver (/ (round (* b scale) d) scale) lft-stream))
                (t (call-with-approximation (refine-lft-stream lft-stream)
                                            n-bits receiver)))))))

(defun bounded-lft-stream (low high thunk)
  "Return the value of THUNK, an LFT-STREAM known to lie between the
rationals LOW and HIGH.  THUNK is not called until more has to be known
about the value than that."
  (let ((bounds (make-lft high low
                          1    1)))
    (cons-lft-stream bounds (funcall (inverse-lft bounds) (funcall thunk)))))

(defgeneric ->lft-stream (number)
  (:method ((number lft-stream))
    number)
  (:method ((number integer))
    (%rat->lft-stream number 1))
  (:method ((number cl:rational))
    (%rat->lft-stream (numerator number) (denominator number)))
  (:method ((number single-float))
    (->lft-stream (rational number)))
  (:method ((number double-float))
    (->lft-stream (rational number))))

;;; If a^2 is near n, (ax + n)/(x + a) maps [0, infinity] into itself and
;;; contracts it strongly towards its fixed point, the square root of n.
(defun %sqrt-rat (p q)
  "Return the square root of P/Q as an infinite LFT-STREAM.  P and Q must
be positive integers, and P/Q must not be a perfect square.

The square root of P/Q is that of PQ divided by Q.  The stream for the
square root of PQ is circular, so it takes constant space.  Each term is
worth at least 2.5 bits, and more the larger PQ is."
  (let* ((n (* p q))
         (floor (isqrt n))
         (nearest (if (> (- n (* floor floor)) floor)
                      (+ floor 1)
                      floor)))
    (funcall (lft-divide-by-rat q)
             (circular-lft-stream (make-lft nearest n
                                            1       nearest)))))

(defun sqrt-rat (rat)
  "Return the square root of the non-negative rational RAT as an
LFT-STREAM.  The stream is finite if the root is rational.  %SQRT-RAT
would give an infinite stream, whose decimal digits never settle."
  (when (minusp rat)
    (error "Cannot take the square root of a negative number."))
  (let ((root (/ (isqrt (numerator rat)) (isqrt (denominator rat)))))
    (if (= (* root root) rat)
        (->lft-stream root)
        (%sqrt-rat (numerator rat) (denominator rat)))))

(defmethod sqrt ((number cl:rational))
  (sqrt-rat number))

(defun %exp-rat (x)
  "Return the exponential of the positive rational X.  The number of
terms combined at the start is proportional to X.

If X is greater than 2, the first term has a negative coefficient, so it
does not map [0, infinity] into itself.  All the other terms do, so
combine terms until the first one does as well."
  (check-type x (cl:rational (0) cl:*))
  (let next ((lft-stream (cons-lft-stream
                          (make-lft (+ 2 x) x
                                    (- 2 x) x)
                          (lft-stream-map (lambda (n)
                                            (make-lft (+ (* 4 n) 2) x
                                                      x             0))
                                          (naturals)))))
    (if (range? (stream-car lft-stream))
        lft-stream
        (next (refine-lft-stream lft-stream)))))

(defun %log-rat (x)
  (check-type x (cl:rational (1) cl:*))
  (cons-lft-stream
   lft-sign-positive
   (lft-stream-map
    (lambda (n)
      (funcall (make-lft 0             (- x 1)
                         (- x 1) (+ (* n 2) 1))
               (make-lft 0       (+ n 1)
                         (+ n 1)       2)))
    (integers))))

(defun %rat-pow (x y)
  (check-type x (cl:rational (1) cl:*))
  (check-type y (cl:rational (0) (1)))
  (cons-lft-stream
   lft-sign-positive
   (cons-lft-stream
    (make-lft y 1
              0 1)
    (lft-stream-map
     (lambda (n)
       (funcall (make-lft 0             (- x 1)
                          (- x 1) (- (* n 2) 1))
                (make-lft 0       (- n y)
                          (+ n y)       2)))
     (naturals)))))

(defparameter ramanujan-pi-stream
  ;; sqrt(10005)/pi
  (if (boundp 'ramanujan-pi-stream)
      ramanujan-pi-stream
      (labels ((l (n)
                 (let ((c (* (- (* 2 n) 1)
                             (- (* 6 n) 5)
                             (- (* 6 n) 1)
                             (+ (* 545140134 n)
                                13591409)))
                       (d (* (- (* 2 n) 1)
                             (- (* 6 n) 5)
                             (- (* 6 n) 1)
                             (+ n 1)))
                       (e (* 10939058860032000 n n n n)))
                   (cons-lft-stream (make-lft (- e d c) (- (+ e d) c)
                                              (+ e d c) (- e (- d c)))
                                    (l (+ n 1))))))
        (cons-lft-stream (make-lft 6795705 6795704
                                   213440  213440)
                         (l 1)))))

(defun big-k-stream (numerators denominators)
  (cons-lft-stream (make-lft 0 (stream-car numerators)
                             1 (stream-car denominators))
                   (big-k-stream (stream-cdr numerators) (stream-cdr denominators))))

(defun %atan-quotient (z-squared)
  "Return atan(z)/z for 0 < z <= 1, given the rational Z-SQUARED.  Z itself
may be irrational."
  (check-type z-squared (cl:rational (0) 1))
  (cons-lft-stream (make-lft 0 1
                             1 1)
                   (big-k-stream (stream-map (lambda (n-squared)
                                               (* z-squared n-squared))
                                             ;; NB: do not use STREAM:SQUARES here --
                                             ;; it calls an undefined STREAM::SQUARE.
                                             (stream-map #'square (naturals)))
                                 (stream-cdr (odds)))))

(defun %rat-atan (z)
  (check-type z (cl:rational (0) 1))
  (* z (%atan-quotient (square z))))

;; NB: %RAT-TAN is defined in BINARY-EXPRESSION.LISP (which loads after
;; this file and depends on it), not here. That definition has a wider
;; domain ((-1, 1) vs. this file's former (0, 1)) and is built on the
;; more general BINARY-EXPRESSION/BILFT machinery, so it is the version
;; actually used throughout the system; keeping two same-named
;; definitions around was dead, confusing duplication.

(defparameter euler-gompertz
  (big-k-stream (cons-stream 1 (double-stream (naturals)))
                (ones)))



