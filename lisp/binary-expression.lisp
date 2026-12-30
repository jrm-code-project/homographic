;;; -*- Lisp -*-

;;; The algorithms for binary expressions were developed by William Gosper.

(in-package "LINEAR-FRACTIONAL-TRANSFORMATION")

(defclass binary-expression ()
  ((generation :initarg :generation
               :initform 0)
   (bilft :initarg :bilft
          :initform (error "Required initarg :bilft was omitted."))
   (delayed-left :initarg :delayed-left
                 :initform (error "Required initarg :delayed-left was omitted."))
   (delayed-right :initarg :delayed-right
                  :initform (error "Required initarg :delayed-right was omitted."))))

(defmethod funcall-lft (lft (arg binary-expression))
  (make-instance 'binary-expression
                 :generation (slot-value arg 'generation)
                 :bilft (funcall lft (slot-value arg 'bilft))
                 :delayed-left (slot-value arg 'delayed-left)
                 :delayed-right (slot-value arg 'delayed-right)))

(defun call-with-first-term (lft-stream receiver)
  "Call RECEIVER with the first LFT of LFT-STREAM and a promise for the rest,
or NIL if there is no more to know.

If the value is already known exactly, there is no more to know even if
there are more terms, and the LFT is one that is constant for every x,
including infinity.  Such a stream is empty, or begins with a term like
(0x + 13)/(0x + 2), which is what multiplying by zero leaves.  That term is
0/0 at infinity, so a BILFT that absorbed it could never be resolved."
  (if (empty-stream? lft-stream)
      (funcall receiver (make-lft 1 1
                                  0 0)
               nil)
      (let* ((lft (stream-car lft-stream))
             (value (exact-constant-value lft)))
        (cond (value (funcall receiver
                              (make-lft (numerator value) (numerator value)
                                        (denominator value) (denominator value))
                              nil))
              ((exact-infinity? lft) (funcall receiver (make-lft 1 1
                                                                 0 0)
                                              nil))
              (t (funcall receiver lft (stream-delayed-cdr lft-stream)))))))

(defun refine-left (binary-expression)
  (let ((delayed-left (slot-value binary-expression 'delayed-left)))
    (if (null delayed-left)
        (error "Attempt to refine-left on empty stream.")
        (call-with-first-term
         (force delayed-left)
         (lambda (lft rest)
           (make-instance 'binary-expression
                          :generation (+ (slot-value binary-expression 'generation) 1)
                          :bilft (compose-bilft-lft-x
                                  (slot-value binary-expression 'bilft)
                                  lft)
                          :delayed-left rest
                          :delayed-right (slot-value binary-expression 'delayed-right)))))))

(defun refine-right (binary-expression)
  (let ((delayed-right (slot-value binary-expression 'delayed-right)))
    (if (null delayed-right)
        (error "Attempt to refine-right on empty stream.")
        (call-with-first-term
         (force delayed-right)
         (lambda (lft rest)
           (make-instance 'binary-expression
                          :generation (+ (slot-value binary-expression 'generation) 1)
                          :bilft (compose-bilft-lft-y
                                  (slot-value binary-expression 'bilft)
                                  lft)
                          :delayed-left (slot-value binary-expression 'delayed-left)
                          :delayed-right rest))))))

(defun refine-fairly (binary-expression)
  (if (zerop (mod (slot-value binary-expression 'generation) 2))
      (if (null (slot-value binary-expression 'delayed-left))
          (refine-right binary-expression)
          (refine-left binary-expression))
      (if (null (slot-value binary-expression 'delayed-right))
          (refine-left binary-expression)
          (refine-right binary-expression))))

(defun bilft-pole-operand (bilft)
  "Say which operand, ranging over [0, infinity], lets BILFT take both large
positive and large negative values:

  :LEFT or :RIGHT if the denominator changes sign with that operand,
                  whatever the other one is,
  :EITHER         if the denominator is zero at one end of one operand, and
                  the sign of the numerator there depends on the other,
  NIL             otherwise, including when it is not clear."
  (check-type bilft bilft)
  (let ((a (slot-value bilft 'a))
        (b (slot-value bilft 'b))
        (c (slot-value bilft 'c))
        (d (slot-value bilft 'd))
        (e (slot-value bilft 'e))
        (f (slot-value bilft 'f))
        (g (slot-value bilft 'g))
        (h (slot-value bilft 'h)))
    (flet ((opposite? (left right)
             (or (and (minusp left) (plusp right))
                 (and (plusp left) (minusp right)))))
      (flet ((both-infinities? (left-numerator right-numerator
                                left-denominator right-denominator)
               (and (cl:zerop left-denominator)
                    (cl:zerop right-denominator)
                    (opposite? left-numerator right-numerator))))
        (cond ((and (plusp e) (plusp f) (plusp g) (plusp h))
               ;; The usual case, tested first because this is an inner loop.
               nil)
              ((or (both-infinities? a c e g)  ; y = infinity
                   (both-infinities? b d f h)  ; y = 0
                   (both-infinities? a b e f)  ; x = infinity
                   (both-infinities? c d g h)) ; x = 0
               :either)
              ((and (opposite? e f) (opposite? g h) (not (opposite? e g)))
               :right)
              ((and (opposite? e g) (opposite? f h) (not (opposite? e f)))
               :left)
              (t nil))))))

(defun refine-disjoint (binary-expression)
  "Refine the operand that is most likely to narrow the range.

That is the one suggested by BILFT-DISJOINT?, except that its suggestion is
of no use if the other operand is what makes the range infinite.  For
example, if the left operand of a product is an irrational zero and the
right one might still be infinite, it would suggest the left one forever.

Do not refine an operand without a reason.  It may be defined in terms of
the result, or be an infinite regress that is meant to be examined late."
  (if (null (slot-value binary-expression 'delayed-left))
      (refine-right binary-expression)
      (if (null (slot-value binary-expression 'delayed-right))
          (refine-left binary-expression)
          (let ((bilft (slot-value binary-expression 'bilft)))
            (ecase (bilft-pole-operand bilft)
              (:left (refine-left binary-expression))
              (:right (refine-right binary-expression))
              (:either (refine-fairly binary-expression))
              ((nil) (if (bilft-disjoint? bilft)
                         (refine-right binary-expression)
                         (refine-left binary-expression))))))))

(defun binary-expression-minus-p (binary-expression)
  (bilft-minus-p (slot-value binary-expression 'bilft)
                 (constantly t)
                 (constantly nil)
                 (lambda ()
                   (binary-expression-minus-p (refine-disjoint binary-expression)))))

(defun binary-expression-zero-p (binary-expression)
  (bilft-zero-p (slot-value binary-expression 'bilft)
                (constantly t)
                (constantly nil)
                (lambda ()
                  (binary-expression-zero-p (refine-disjoint binary-expression)))))

(defun binary-expression-truncate (binary-expression)
  (bilft-truncate
   (slot-value binary-expression 'bilft)
   (lambda (integer-value fractional-part)
     (values integer-value
             (make-instance 'binary-expression
                            :generation (slot-value binary-expression 'generation)
                            :bilft fractional-part
                            :delayed-left (slot-value binary-expression 'delayed-left)
                            :delayed-right (slot-value binary-expression 'delayed-right))))
   (lambda ()
     (binary-expression-truncate (refine-disjoint binary-expression)))))

(defun binary-expression-decompose-sign (binary-expression)
  (try-decompose-sign
   (slot-value binary-expression 'bilft)
   (lambda (sign factor)
     (values sign (make-instance 'binary-expression
                                  :generation (slot-value binary-expression 'generation)
                                  :bilft factor
                                  :delayed-left (slot-value binary-expression 'delayed-left)
                                  :delayed-right (slot-value binary-expression 'delayed-right))))
   (lambda ()
     (binary-expression-decompose-sign (refine-disjoint binary-expression)))))

(defun binary-expression-decompose-digit (binary-expression)
  (try-decompose-digit
   (slot-value binary-expression 'bilft)
   (lambda (digit factor)
     (values digit (make-instance 'binary-expression
                                  :generation (slot-value binary-expression 'generation)
                                  :bilft factor
                                  :delayed-left (slot-value binary-expression 'delayed-left)
                                  :delayed-right (slot-value binary-expression 'delayed-right))))
   (lambda ()
     (binary-expression-decompose-digit (refine-disjoint binary-expression)))))

(defun binary-expression->lft-digit-stream (binary-expression)
  (let ((value (exact-constant-value (slot-value binary-expression 'bilft))))
    (if value
        ;; The remaining value is already known exactly (every input
        ;; stream this binary-expression depends on has been exhausted
        ;; and collapsed to a constant -- see EXACT-CONSTANT-VALUE).
        ;; Emit it via the ordinary terminating rational-stream
        ;; constructor instead of continuing to pick between
        ;; LFT-DIGIT-HIGH/LFT-DIGIT-LOW forever: for a value sitting
        ;; exactly on the high/low boundary (e.g. any positive
        ;; integer), that redundant-binary choice cycles forever
        ;; without ever terminating, which would prevent any downstream
        ;; consumer (such as LFT-STREAM-TRUNCATE's decimal-digit
        ;; convergence) from ever making progress.
        (->lft-stream value)
        ;; Likewise for an exact infinity, which arises when an exact
        ;; zero is computed as -1/infinity.
        (if (exact-infinity? (slot-value binary-expression 'bilft))
            (infinite-lft-stream)
            (multiple-value-bind (digit remainder) (binary-expression-decompose-digit binary-expression)
              (cons-lft-stream digit
                               (binary-expression->lft-digit-stream remainder)))))))

(defun binary-expression->lft-stream (binary-expression)
  (multiple-value-bind (sign remainder) (binary-expression-decompose-sign binary-expression)
    (cons-lft-stream sign (binary-expression->lft-digit-stream remainder))))

(defmethod print-object ((obj binary-expression) cl:stream)
  (print-unreadable-object (obj cl:stream :type t)
    (print-lft-stream-as-decimal
     (binary-expression->lft-stream obj)
     cl:stream)))

(defmethod funcall-bilft (bilft (x lft-stream) (y lft-stream))
  (call-with-first-term
   x
   (lambda (x-lft x-rest)
     (call-with-first-term
      y
      (lambda (y-lft y-rest)
        (binary-expression->lft-stream
         (make-instance 'binary-expression
                        :generation 0
                        :bilft (compose-bilft-lft-x
                                (compose-bilft-lft-y bilft y-lft)
                                x-lft)
                        :delayed-left x-rest
                        :delayed-right y-rest)))))))

(defmethod funcall-bilft (bilft (x lft-stream) (y promise))
  (call-with-first-term
   x
   (lambda (x-lft x-rest)
     (binary-expression->lft-stream
      (make-instance 'binary-expression
                     :generation 0
                     :bilft (compose-bilft-lft-x bilft x-lft)
                     :delayed-left x-rest
                     :delayed-right y)))))

(defmethod funcall-bilft (bilft (x promise) (y lft-stream))
  (call-with-first-term
   y
   (lambda (y-lft y-rest)
     (binary-expression->lft-stream
      (make-instance 'binary-expression
                     :generation 0
                     :bilft (compose-bilft-lft-y bilft y-lft)
                     :delayed-left x
                     :delayed-right y-rest)))))

(defun bilft-substitute-x (bilft numerator denominator)
  "Return the LFT in y that results from substituting x =
NUMERATOR/DENOMINATOR in BILFT.  DENOMINATOR may be zero, meaning x =
infinity."
  (check-type bilft bilft)
  (check-type numerator integer)
  (check-type denominator integer)
  (flet ((coefficient (x-slot constant-slot)
           (+ (* (slot-value bilft x-slot) numerator)
              (* (slot-value bilft constant-slot) denominator))))
    (make-lft (coefficient 'a 'c) (coefficient 'b 'd)
              (coefficient 'e 'g) (coefficient 'f 'h))))

;; A rational operand turns the BILFT into an LFT of the other operand.
(defmethod funcall-bilft (bilft (x cl:rational) (y lft-stream))
  (funcall (bilft-substitute-x bilft (numerator x) (denominator x)) y))

(defmethod funcall-bilft (bilft (x lft-stream) (y cl:rational))
  (funcall (bilft-substitute-x (transpose-bilft bilft) (numerator y) (denominator y)) x))

(defun unfold-expression-tree-1 (left generate counter)
  (funcall (funcall generate counter)
           left
           (delay-lft-stream (unfold-expression-tree-1 left generate (+ counter 1)))))

(defun unfold-expression-tree (root-bilft left generate)
  (funcall root-bilft
           left
           (delay-lft-stream (unfold-expression-tree-1 left generate 1))))

(defmethod add2 ((left lft-stream) (right lft-stream))
  (bilft-add left right))

(defmethod multiply2 ((left lft-stream) (right lft-stream))
  (bilft-multiply left right))

;;; The algorithms for unfolded expression trees were developed by
;;; Peter Potts.

(defun atan-expression-tree (u)
  "Return the arctangent of (U - 1)/(U + 1) for a non-negative LFT-STREAM U."
  (unfold-expression-tree
   (make-bilft 1 1 -1 -1
               2 0  0  2)
   u
   (lambda (n)
     (make-bilft (+ (* 2 n) 1) n 0 (+ n 1)
                 (+ n 1)       0 n (+ (* 2 n) 1)))))

(defun %atan-lft-stream (lft-stream)
  (atan-expression-tree (funcall (inverse-lft lft-sign-zero) lft-stream)))

(defun %exp-lft-stream (lft-stream)
  (unfold-expression-tree-1
   (funcall (inverse-lft lft-sign-zero) lft-stream)
   (lambda (n)
       (make-bilft (+ (* 2 n) 2) (+ (* 2 n) 1) (* 2 n) (+ (* 2 n) 1)
                   (+ (* 2 n) 1) (* 2 n) (+ (* 2 n) 1) (+ (* 2 n) 2)))
   0))

(defun %log-lft-stream (lft-stream)
  (unfold-expression-tree
   (make-bilft 1 1 -1 -1
               0 1  1  0)
   lft-stream
   (lambda (n)
     (make-bilft n (+ (* n 2) 1)       (+ n 1) 0
                 0       (+ n 1) (+ (* n 2) 1) n))))

(defun %sqrt-lft-stream (lft-stream)
  ;; (unfold-expression-tree-1
  ;;   lft-stream
  ;;   (constantly (make-bilft 1 2 1 0
  ;;                           0 1 2 1))
  ;;   0)
  (let ((stream nil))
    (setq stream
          (funcall (make-bilft 1 2 1 0
                               0 1 2 1)
                   lft-stream
                   (delay-lft-stream stream)))
    stream))

(defun %square-lft-stream (lft-stream)
  (bilft-multiply lft-stream lft-stream))

(defparameter bilft-tan-root
  (make-bilft 1 1 -1 -1
              2 0  0  2)
  "The root of the expression tree for tangent.")

(defun bilft-tan-node (n)
  "Return the BILFT at depth N, N >= 1, of the expression tree for tangent."
  (make-bilft (+ (* 2 n) 1) (- (* 2 n) 1) (+ (* 2 n) 1) (+ (* 2 n) 3)
              (+ (* 2 n) 3) (+ (* 2 n) 1) (- (* 2 n) 1) (+ (* 2 n) 1)))

(defun %tan-lft-stream (lft-stream)
  (unfold-expression-tree
   bilft-tan-root
   (funcall (inverse-lft lft-sign-zero) lft-stream)
   #'bilft-tan-node))

(defun %rat-tan (x)
  "Return the tangent of the rational X.  The number of terms combined at
the start is proportional to the magnitude of X.

This is the expression tree of %TAN-LFT-STREAM, but since X is known
exactly, it can be substituted into each BILFT.  That leaves LFTs, so the
tree becomes a plain LFT-STREAM, which is far cheaper to evaluate.

Term N maps [0, infinity] into itself only if N >= |X| - 1/2, so combine
the terms before that with the first one."
  (check-type x (cl:rational cl:* cl:*))
  ;; (1 + x)/(1 - x), the inverse of LFT-SIGN-ZERO applied to X.
  (let ((numerator   (+ (denominator x) (numerator x)))
        (denominator (- (denominator x) (numerator x))))
    (let next ((lft-stream (cons-lft-stream
                            (bilft-substitute-x bilft-tan-root numerator denominator)
                            (lft-stream-map (lambda (n)
                                              (bilft-substitute-x (bilft-tan-node n)
                                                                  numerator denominator))
                                            (naturals))))
               (n 1))
      (if (>= n (- (abs x) 1/2))
          lft-stream
          (next (refine-lft-stream lft-stream) (+ n 1))))))
