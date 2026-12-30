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
  (if (zerop left)
      0
      (funcall (lft-multiply-by-rat left) right)))

(defmethod multiply2 ((left lft-stream) (right cl:rational))
  (multiply2 right left))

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

(defun lft-precision (lft)
  "Return an integer K such that the values of LFT, for x in [0, infinity],
are within 2^-K of each other, or NIL if they are unbounded as far as can be
seen from the signs of the coefficients.  LFT must not be constant."
  (let ((a (slot-value lft 'a))
        (b (slot-value lft 'b))
        (c (slot-value lft 'c))
        (d (slot-value lft 'd)))
    (and (plusp c)
         (plusp d)
         ;; The values lie between a/c and b/d.
         (cl:- (cl:+ (integer-length c) (integer-length d))
               2
               (integer-length (cl:- (cl:* a d) (cl:* b c)))))))

(defun refine-lft-stream-times (lft-stream count)
  "Absorb the next COUNT terms of LFT-STREAM into its first term."
  (if (cl:zerop count)
      lft-stream
      (refine-lft-stream-times (refine-lft-stream lft-stream) (cl:- count 1))))

(defun refine-to-precision (lft-stream n-bits)
  "Refine LFT-STREAM until its value is known to within 2^-N-BITS, or is an
exact constant or infinity.

Finding the precision takes longer than absorbing a term, so do not do it
after each one.  Absorb most of the terms that seem to be needed, judging by
the progress so far, but no more than twice as many as the last time."
  (let next ((lft-stream lft-stream)
             (count 1)
             (previous nil))
    (let ((lft (stream-car lft-stream)))
      (if (or (exact-constant-value lft)
              (exact-infinity? lft))
          lft-stream
          (let ((precision (lft-precision lft)))
            (cond ((null precision)
                   (next (refine-lft-stream lft-stream) 1 nil))
                  ((cl:>= precision n-bits) lft-stream)
                  (t (let* ((gain (if previous (cl:- precision previous) 0))
                            (estimate (if (plusp gain)
                                          (cl:floor (cl:* 3 count (cl:- n-bits precision))
                                                    (cl:* 4 gain))
                                          1))
                            (count* (cl:max 1 (cl:min estimate (cl:* 2 count)))))
                       (next (refine-lft-stream-times lft-stream count*)
                             count*
                             precision)))))))))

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

(defun huge-integer-part? (lft)
  "True if the values of LFT at both ends of its range are finite, and one
has an integer part of more than about 100 bits."
  (let ((left (ratio-exponent (abs (slot-value lft 'a)) (abs (slot-value lft 'c))))
        (right (ratio-exponent (abs (slot-value lft 'b)) (abs (slot-value lft 'd)))))
    (and left
         right
         (cl:> (cl:max left right) 100))))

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
         (let ((refined (refine-lft-stream lft-stream)))
           (lft-stream-truncate
            ;; The integer part cannot be known before the value is known to
            ;; within 1.  Computing a huge integer after each term, only to
            ;; find that it is not settled yet, would take most of the time.
            ;; A small one takes less time than finding the precision does.
            (if (huge-integer-part? (stream-car refined))
                (refine-to-precision refined 0)
                refined)))))))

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

(defun lft-digit (n-bits index)
  "Return the LFT that is equivalent to N-BITS of the one-bit digits.

Let u = (x - 1)/(x + 1), which maps [0, infinity] to [-1, 1].  The digit
stands for the interval of u from (INDEX - 1)/2^N-BITS to
(INDEX + 1)/2^N-BITS.  INDEX must be between -2^N-BITS and 2^N-BITS,
exclusive.  The one-bit digits LFT-DIGIT-LOW, LFT-DIGIT-ZERO and
LFT-DIGIT-HIGH have the indexes -1, 0 and 1."
  (check-type n-bits (integer 0 cl:*))
  (check-type index integer)
  (let ((above (cl:+ (ash 1 n-bits) index))
        (below (cl:- (ash 1 n-bits) index)))
    (make-lft (cl:+ above 1) (cl:- above 1)
              (cl:- below 1) (cl:+ below 1))))

(defun call-with-fraction-bounds (numerator denominator precision receiver)
  "Call RECEIVER with integers LOW and HIGH, such that NUMERATOR divided by
(NUMERATOR + DENOMINATOR) is between LOW/2^PRECISION and HIGH/2^PRECISION.
Neither argument may be negative, and they may not both be zero.

Only the leading bits of the arguments are examined, so the cost depends on
PRECISION and not on their size.  If PRECISION is at most 28, everything
after the initial shift is fixnum arithmetic."
  (declare (type (integer 0) numerator denominator)
           (type (integer 1) precision))
  (let* ((sum (cl:+ numerator denominator))
         (shift (cl:max 0 (cl:- (integer-length sum) (cl:+ precision 4))))
         (leading-numerator (ash numerator (cl:- shift)))
         (leading-sum (ash sum (cl:- shift)))
         ;; The bits shifted out are worth less than 1.
         (slack (if (cl:zerop shift) 0 1)))
    (funcall receiver
             (values (cl:floor (ash leading-numerator precision)
                               (cl:+ leading-sum slack)))
             (cl:min (ash 1 precision)
                     (values (cl:ceiling (ash (cl:+ leading-numerator slack) precision)
                                         leading-sum))))))

(defgeneric call-with-range-bounds (object precision receiver)
  (:documentation "Call RECEIVER with integers LOW and HIGH, such that
v/(v + 1) is between LOW/2^PRECISION and HIGH/2^PRECISION for every value v
of OBJECT, an LFT or BILFT, when its operands range over [0, infinity].
Every coefficient of OBJECT must be non-negative, and its range must be
within [0, infinity].")
  (:method ((lft lft) precision receiver)
    (call-with-fraction-bounds
     (slot-value lft 'a) (slot-value lft 'c) precision
     (lambda (low-1 high-1)
       (call-with-fraction-bounds
        (slot-value lft 'b) (slot-value lft 'd) precision
        (lambda (low-2 high-2)
          (funcall receiver (cl:min low-1 low-2) (cl:max high-1 high-2)))))))
  (:method ((bilft bilft) precision receiver)
    ;; The extreme values are at the corners.
    (flet ((call-with-pair (numerator-1 denominator-1 numerator-2 denominator-2 receiver)
             (call-with-fraction-bounds
              numerator-1 denominator-1 precision
              (lambda (low-1 high-1)
                (call-with-fraction-bounds
                 numerator-2 denominator-2 precision
                 (lambda (low-2 high-2)
                   (funcall receiver (cl:min low-1 low-2) (cl:max high-1 high-2))))))))
      (call-with-pair
       (slot-value bilft 'a) (slot-value bilft 'e)
       (slot-value bilft 'b) (slot-value bilft 'f)
       (lambda (low-1 high-1)
         (call-with-pair
          (slot-value bilft 'c) (slot-value bilft 'g)
          (slot-value bilft 'd) (slot-value bilft 'h)
          (lambda (low-2 high-2)
            (funcall receiver (cl:min low-1 low-2) (cl:max high-1 high-2)))))))))

(defgeneric non-negative-range? (object)
  (:documentation "True if the coefficients of OBJECT, an LFT or BILFT, are
all non-negative and its range is within [0, infinity].")
  (:method ((lft lft))
    (and (range? lft)
         (not (minusp (slot-value lft 'a)))
         (not (minusp (slot-value lft 'b)))
         (not (minusp (slot-value lft 'c)))
         (not (minusp (slot-value lft 'd)))))
  (:method ((bilft bilft))
    (and (range? bilft)
         (not (minusp (slot-value bilft 'a)))
         (not (minusp (slot-value bilft 'b)))
         (not (minusp (slot-value bilft 'c)))
         (not (minusp (slot-value bilft 'd)))
         (not (minusp (slot-value bilft 'e)))
         (not (minusp (slot-value bilft 'f)))
         (not (minusp (slot-value bilft 'g)))
         (not (minusp (slot-value bilft 'h))))))

(defun ratio-exponent (numerator denominator)
  "Return an integer K such that NUMERATOR/DENOMINATOR > 2^K, or NIL if the
ratio is infinite.  NUMERATOR must be positive unless DENOMINATOR is, and
neither may be negative.  This is within 2 of the largest such integer, if
NUMERATOR is not zero, and takes no arithmetic on the arguments."
  (declare (type (integer 0) numerator denominator))
  (cond ((cl:zerop denominator) nil)
        ;; Zero is not greater than any power, but any negative answer will do.
        ((cl:zerop numerator) -1)
        (t (cl:- (integer-length numerator) (integer-length denominator) 1))))

(defun minimum-exponent (&rest exponents)
  "Return the least of EXPONENTS, ignoring any that are NIL, or 0 if all are."
  (let ((finite (remove nil exponents)))
    (if (null finite)
        0
        (fold-left #'cl:min (first finite) (rest finite)))))

(defgeneric try-decompose-scale (object minimum if-success if-failure)
  (:documentation "If every value of OBJECT, an LFT or BILFT, is known to be
greater than 2^K, or every one less than 2^-K, where K is at least MINIMUM,
call IF-SUCCESS with 2^K (x + 1) or its mirror image x/(2^K (x + 1)), and the
remaining factor.  Otherwise call IF-FAILURE.  The coefficients of OBJECT must
be non-negative.

This is for huge and tiny values.  A digit from LFT-DIGIT would do, but these
need only shifts and subtractions, and if the size of the coefficients of
OBJECT is due to a power of two, it cancels out of the factor.")
  (:method ((lft lft) minimum if-success if-failure)
    (let ((a (slot-value lft 'a))
          (b (slot-value lft 'b))
          (c (slot-value lft 'c))
          (d (slot-value lft 'd)))
      (let ((above (minimum-exponent (ratio-exponent a c) (ratio-exponent b d))))
        (if (cl:>= above minimum)
            (flet ((numerator* (n d) (cl:- n (ash d above))))
              (funcall if-success (make-lft (ash 1 above) (ash 1 above)
                                       0 1)
                       (make-lft (numerator* a c) (numerator* b d)
                                 (ash c above) (ash d above))))
            (let ((below (minimum-exponent (ratio-exponent c a) (ratio-exponent d b))))
              (if (cl:>= below minimum)
                  (flet ((denominator* (n d) (cl:- d (ash n below))))
                    (funcall if-success (make-lft 1 0
                                         (ash 1 below) (ash 1 below))
                             (make-lft (ash a below) (ash b below)
                                       (denominator* a c) (denominator* b d))))
                  (funcall if-failure)))))))
  (:method ((bilft bilft) minimum if-success if-failure)
    (let ((a (slot-value bilft 'a))
          (b (slot-value bilft 'b))
          (c (slot-value bilft 'c))
          (d (slot-value bilft 'd))
          (e (slot-value bilft 'e))
          (f (slot-value bilft 'f))
          (g (slot-value bilft 'g))
          (h (slot-value bilft 'h)))
      (let ((above (minimum-exponent (ratio-exponent a e) (ratio-exponent b f)
                                     (ratio-exponent c g) (ratio-exponent d h))))
        (if (cl:>= above minimum)
            (flet ((numerator* (n d) (cl:- n (ash d above))))
              (funcall if-success (make-lft (ash 1 above) (ash 1 above)
                                       0 1)
                       (make-bilft (numerator* a e) (numerator* b f)
                                   (numerator* c g) (numerator* d h)
                                   (ash e above) (ash f above)
                                   (ash g above) (ash h above))))
            (let ((below (minimum-exponent (ratio-exponent e a) (ratio-exponent f b)
                                           (ratio-exponent g c) (ratio-exponent h d))))
              (if (cl:>= below minimum)
                  (flet ((denominator* (n d) (cl:- d (ash n below))))
                    (funcall if-success (make-lft 1 0
                                         (ash 1 below) (ash 1 below))
                             (make-bilft (ash a below) (ash b below)
                                         (ash c below) (ash d below)
                                         (denominator* a e) (denominator* b f)
                                         (denominator* c g) (denominator* d h))))
                  (funcall if-failure))))))))

(defparameter *digit-precisions* '(28 112 448 1792 7168)
  "The precisions, in increasing order, with which TRY-DECOMPOSE-DIGITS
examines a range.  The first should be at most 28; see
CALL-WITH-FRACTION-BOUNDS.  The last limits the size of a digit, because it
would be a waste to compute a million bits for a consumer that needs 53.")

(defun try-decompose-digits (lft if-success if-failure)
  "If at least two bits of LFT, an LFT or BILFT, are already determined,
call IF-SUCCESS with a digit LFT that has nearly all of the determined bits,
up to a limit, and the remaining factor.  Otherwise call IF-FAILURE, but that
does not mean that no digit is possible: the bounds used here are slightly too
wide to tell if the range just fits into a one-bit digit."
  (let next ((precisions *digit-precisions*))
    (destructuring-bind (precision . more-precisions) precisions
      (call-with-range-bounds
       lft precision
       (lambda (low high)
         ;; 2^-N-BITS is at least the width of the range of u.  Then some
         ;; digit of that size contains the range, wherever it is.
         (let* ((width (cl:- high low))
                (n-bits (cl:- precision 1 (integer-length (cl:- width 1)))))
           (flet ((emit ()
                    (let* ((limit (cl:- (ash 1 n-bits) 1))
                           (center (cl:- (values (cl:round (cl:+ low high)
                                                           (ash 1 (cl:- precision n-bits))))
                                         (ash 1 n-bits)))
                           (digit (lft-digit n-bits (cl:max (cl:- limit)
                                                            (cl:min limit center)))))
                      (funcall if-success digit (funcall (inverse-lft digit) lft)))))
             (cond ((or (cl:zerop width) ; an exact constant or infinity
                        (cl:< n-bits 2))
                    (funcall if-failure))
                   ((or (null more-precisions)
                        (cl:<= n-bits (cl:- precision 8)))
                    (emit))
                   ;; There may be many more bits.
                   (t (try-decompose-scale
                       lft (cl:- precision 8)
                       if-success
                       (lambda () (next more-precisions))))))))))))

(defun try-decompose-digit (lft if-success if-failure)
  "Call IF-SUCCESS with a digit LFT and the factor that it must be composed
with to give LFT, an LFT or BILFT.  The digit has as many bits as are already
determined.  Call IF-FAILURE if not even one is."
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
        (flet ((try-one-bit ()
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
                        if-failure)))))))
          (if (non-negative-range? lft)
              (try-decompose-digits lft if-success #'try-one-bit)
              (try-one-bit))))))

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
  (let* ((refined (refine-to-precision lft-stream (+ n-bits 1)))
         (lft (stream-car refined))
         (value (exact-constant-value lft)))
    (cond (value (funcall receiver value refined))
          ((exact-infinity? lft) (error 'division-by-zero))
          (t (let ((scale (ash 1 (+ n-bits 1))))
               ;; The value lies between a/c and b/d.
               (funcall receiver
                        (/ (round (* (slot-value lft 'b) scale) (slot-value lft 'd)) scale)
                        refined))))))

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



