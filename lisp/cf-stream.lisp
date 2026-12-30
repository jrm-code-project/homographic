;;; -*- Lisp -*-

(in-package "LINEAR-FRACTIONAL-TRANSFORMATION")

(eval-when (:compile-toplevel :load-toplevel :execute)

(defclass cf-stream (stream::stream)
  ())

(defmacro cons-cf-stream (stream-car stream-cdr)
  `(make-instance 'cf-stream
                  :car ,stream-car
                  :delayed-cdr (delay ,stream-cdr)))
)

(defun cf-stream-negative? (cf-stream)
  "True if the first non-zero coefficient of CF-STREAM is negative."
  (cond ((empty-stream? cf-stream) nil)
        ((zerop (stream-car cf-stream)) (cf-stream-negative? (stream-cdr cf-stream)))
        (t (minusp (stream-car cf-stream)))))

(defun cf-stream->lft-stream (cf-stream)
  "Return the LFT-STREAM equal to CF-STREAM.  The non-zero coefficients
must all have the same sign, or the result may be wrong."
  (cond ((empty-stream? cf-stream) the-empty-stream)
        ((cf-stream-negative? cf-stream)
         (cons-lft-stream (make-lft -1 0
                                     0 1)
                          (cf-stream->lft-stream (negate cf-stream))))
        (t (cons-lft-stream (make-lft (stream-car cf-stream) 1
                                      1                      0)
                            (cf-stream->lft-stream (stream-cdr cf-stream))))))

(defmethod print-object ((object cf-stream) cl:stream)
  (print-unreadable-object (object cl:stream :type t)
    (print-lft-stream-as-decimal (cf-stream->lft-stream object) cl:stream)))

(defun lft-stream->cf-stream (lft-stream)
  (if (empty-stream? lft-stream)
      the-empty-stream
      (multiple-value-bind (integer-part fractional-part) (lft-stream-truncate lft-stream)
        (cons-cf-stream integer-part
                        ;; LFT-STREAM-TRUNCATE returns THE-EMPTY-STREAM
                        ;; (not an LFT-STREAM) as FRACTIONAL-PART when the
                        ;; value is an exact integer with no remainder at
                        ;; all; LFT-STREAM-ZERO-P has no method for that
                        ;; (it expects an LFT-STREAM), so it must be
                        ;; checked for before calling LFT-STREAM-ZERO-P,
                        ;; not after.
                        (if (empty-stream? fractional-part)
                            the-empty-stream
                            (multiple-value-bind (zerop refined) (lft-stream-zero-p fractional-part)
                              (if zerop
                                  the-empty-stream
                                  (lft-stream->cf-stream (reciprocal refined)))))))))

(defun canonicalize-cf-stream (cf-stream)
  (cond ((empty-stream? cf-stream) the-empty-stream)
        ((empty-stream? (stream-cdr cf-stream)) cf-stream)
        ((and (= 1 (stream-car (stream-cdr cf-stream)))
              (empty-stream? (stream-cdr (stream-cdr cf-stream))))
         (cons-cf-stream (+ (stream-car cf-stream) 1) the-empty-stream))
        (t
         (cons-cf-stream (stream-car cf-stream) (canonicalize-cf-stream (stream-cdr cf-stream))))))

(defun cf-stream-truncate-delayed (delayed-cf-stream n-elements)
  (if (zerop n-elements)
      the-empty-stream
      (let ((cf-stream (force delayed-cf-stream)))
        ;; Guard against forcing past the actual end of a finite
        ;; cf-stream: once exhausted, FORCE yields THE-EMPTY-STREAM
        ;; (NIL), on which STREAM-CAR/STREAM-DELAYED-CDR have no method.
        (if (empty-stream? cf-stream)
            the-empty-stream
            (cons-cf-stream (stream-car cf-stream)
                            (cf-stream-truncate-delayed (stream-delayed-cdr cf-stream) (- n-elements 1)))))))

(defun cf-stream-truncate (cf-stream n-elements)
  (if (or (zerop n-elements) (empty-stream? cf-stream))
      the-empty-stream
      (cons-cf-stream (stream-car cf-stream)
                      (cf-stream-truncate-delayed (stream-delayed-cdr cf-stream) (- n-elements 1)))))

(defun coefficients->cf-stream (coefficients)
  (if (null coefficients)
      the-empty-stream
      (cons-cf-stream (car coefficients) (coefficients->cf-stream (cdr coefficients)))))

(defun rational->cf-stream (rational)
  (multiple-value-bind (integer-part remainder) (truncate rational)
    (cons-cf-stream integer-part (if (zerop remainder)
                                     the-empty-stream
                                     (rational->cf-stream (reciprocal remainder))))))

(defgeneric ->cf-stream (object)
  (:method ((object lft-stream))
    (lft-stream->cf-stream object))
  (:method ((object integer))
    (rational->cf-stream object))
  (:method ((object ratio))
    (rational->cf-stream object))
  (:method ((object single-float))
    (rational->cf-stream (rational object)))
  (:method ((object double-float))
    (rational->cf-stream (rational object))))

(defun cf-stream->rational (cf-stream)
  (cond ((empty-stream? cf-stream) 'infinity)
        ;; The last coefficient terminates the sum directly -- it must
        ;; NOT recurse one level further into the empty tail (which
        ;; would try to take the RECIPROCAL of the 'INFINITY sentinel
        ;; above and fail).
        ((empty-stream? (stream-cdr cf-stream)) (stream-car cf-stream))
        (t (+ (stream-car cf-stream) (reciprocal (cf-stream->rational (stream-cdr cf-stream)))))))

(defmethod reciprocal ((object cf-stream))
  (if (zerop (stream-car object))
      (stream-cdr object)
      (cons-cf-stream 0 object)))

(defmethod negate ((object cf-stream))
  (cond ((empty-stream? object) the-empty-stream)
        ;; Must check whether the CDR is already exhausted before
        ;; recursing: NEGATE is a method specialized on the CF-STREAM
        ;; class, and THE-EMPTY-STREAM (NIL) is not a CF-STREAM, so
        ;; calling NEGATE on it directly (e.g. via the final element's
        ;; empty tail) would fail with "no applicable method" rather
        ;; than reaching this method's own empty-stream check.
        ((empty-stream? (stream-cdr object))
         (cons-cf-stream (- (stream-car object)) the-empty-stream))
        (t (cons-cf-stream (- (stream-car object)) (negate (stream-cdr object))))))

(defun cf-stream-prefix (left right)
  (if (and (typep left 'cf-stream)
           (typep right 'cf-stream)
           (= (stream-car left) (stream-car right)))
      (cons-cf-stream (stream-car left) (cf-stream-prefix (stream-cdr left) (stream-cdr right)))
      the-empty-stream))

(defun cf-stream-suffix (left right)
  (if (and (typep left 'cf-stream)
           (typep right 'cf-stream)
           (= (stream-car left) (stream-car right)))
      (cf-stream-suffix (stream-cdr left) (stream-cdr right))
      right))

(defun cf-stream-append2-delayed (left delayed-right)
  (if (empty-stream? left)
      (force delayed-right)
      (cons-cf-stream (stream-car left)
                      (cf-stream-append2-delayed (stream-cdr left) delayed-right))))

(defun cf-stream-flatten-append (stream-of-streams)
  ;; STREAM-FOLD-RIGHT-DELAYED's signature is (f stream final) -- these
  ;; two arguments were swapped, which made the fold immediately bottom
  ;; out (treating '() as an already-empty "stream" to fold over) and
  ;; return STREAM-OF-STREAMS itself unflattened instead of appending
  ;; its elements together.
  (stream-fold-right-delayed #'cf-stream-append2-delayed stream-of-streams the-empty-stream))

(defun cf-stream-drop (cf-stream n-elements)
  "Return CF-STREAM without its first N-ELEMENTS, or the empty stream if
it has no more than that."
  (if (or (zerop n-elements) (empty-stream? cf-stream))
      cf-stream
      (cf-stream-drop (stream-cdr cf-stream) (- n-elements 1))))

(defun cf-stream-length (cf-stream)
  "Return the number of coefficients in the finite CF-STREAM."
  (let next ((cf-stream cf-stream)
             (length 0))
    (if (empty-stream? cf-stream)
        length
        (next (stream-cdr cf-stream) (+ length 1)))))

(defun limit-stream->cf-stream (limit-stream)
  "Return the CF-STREAM of the limit of LIMIT-STREAM, a stream of ever
better approximations (rationals, floats, or LFT-STREAMs).

A coefficient is accepted when two successive approximations agree on it
and on all those before it.  That is a heuristic: approximations that
agree by accident give a wrong coefficient.  If LIMIT-STREAM is finite,
its last element is taken to be the limit.  If it is infinite and its
limit is rational, looking for a coefficient past the last one does not
terminate."
  (let next ((approximations (stream-map #'->cf-stream limit-stream))
             (n-accepted 0))
    (cond ((empty-stream? approximations) the-empty-stream)
          ((empty-stream? (stream-cdr approximations))
           (cf-stream-drop (stream-car approximations) n-accepted))
          (t
           (let ((accepted (cf-stream-drop
                            (cf-stream-prefix (stream-car approximations)
                                              (stream-car (stream-cdr approximations)))
                            n-accepted)))
             (if (empty-stream? accepted)
                 ;; Iterate.  Delaying this would nest one FORCE for each
                 ;; approximation that settles nothing.
                 (next (stream-cdr approximations) n-accepted)
                 (cf-stream-append2-delayed
                  accepted
                  (delay (next (stream-cdr approximations)
                               (+ n-accepted (cf-stream-length accepted)))))))))))
