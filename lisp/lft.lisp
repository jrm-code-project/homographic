;;; -*- Lisp -*-

(in-package "LINEAR-FRACTIONAL-TRANSFORMATION")

;;; Arithmetic utilities

;;; The coefficients are always integers, and these functions are the inner
;;; loop of everything else.  So they use the COMMON-LISP operators rather
;;; than the generic ones, which take several times as long.

(declaim (inline 2x1-vector-vector-multiply 2x2-matrix-vector-multiply
                 2x2-matrix-multiply 2x2-matrix-tame-inverse
                 2mx2t-multiply 2tx2m-multiply-x 2tx2m-multiply-y))

(defun leading-products< (a d b c)
  "Compare A D with B C, all positive and with at least 30 bits, by their
leading bits.  Return :LESS or :NOT-LESS, or NIL if that does not decide it."
  (declare (type (integer 1) a b c d))
  (flet ((leading (integer)
           (the (unsigned-byte 30) (ash integer (cl:- 30 (integer-length integer))))))
    ;; An integer is at least LEADING, and less than LEADING + 1, times a
    ;; power of 2.
    (let ((a* (leading a))
          (b* (leading b))
          (c* (leading c))
          (d* (leading d))
          (exponent (cl:- (cl:+ (integer-length a) (integer-length d))
                          (cl:+ (integer-length b) (integer-length c)))))
      (declare (type (unsigned-byte 30) a* b* c* d*))
      ;; The products of the leading parts are within a factor of 4.
      (cond ((cl:> exponent 2) :not-less)
            ((cl:< exponent -2) :less)
            (t (let ((left-shift (cl:max exponent 0))
                     (right-shift (cl:max (cl:- exponent) 0)))
                 (cond ((cl:<= (ash (cl:* (cl:+ a* 1) (cl:+ d* 1)) left-shift)
                               (ash (cl:* b* c*) right-shift))
                        :less)
                       ((cl:>= (ash (cl:* a* d*) left-shift)
                               (ash (cl:* (cl:+ b* 1) (cl:+ c* 1)) right-shift))
                        :not-less)
                       (t nil))))))))

(defun products< (a d b c)
  "True if A D < B C.  Huge integers are not multiplied unless their leading
bits leave it undecided, which is rare."
  (declare (type integer a b c d))
  (flet ((exact () (cl:< (cl:* a d) (cl:* b c))))
    (if (and (typep a 'fixnum) (typep b 'fixnum) (typep c 'fixnum) (typep d 'fixnum))
        (exact)
        (if (and (cl:>= a #x20000000) (cl:>= b #x20000000)
                 (cl:>= c #x20000000) (cl:>= d #x20000000))
            (ecase (leading-products< a d b c)
              (:less t)
              (:not-less nil)
              ((nil) (exact)))
            (exact)))))

(defun 2x1v< (a
              b

              c
              d)
  "Returns T if a/b < c/d.  Note: B and D must be positive."
  (products< a d b c))

(define-compiler-macro 2x1v< (a
                              b

                              c
                              d)
  `(products< ,a ,d ,b ,c))

(defun 2x2m<2x1v (a b
                  c d

                  e
                  f)
  "Returns TRUE if both a/c and b/d are less than e/f"
  (and (2x1v< a
              c

              e
              f)
       (2x1v< b
              d

              e
              f)))

(define-compiler-macro 2x2m<2x1v (a b
                                  c d

                                  e
                                  f)
  (let ((e-var (gensym "E"))
        (f-var (gensym "F")))
    `(let ((,e-var ,e)
           (,f-var ,f))
       (and (2x1v< ,a
                   ,c

                   ,e-var
                   ,f-var)
            (2x1v< ,b
                   ,d

                   ,e-var
                   ,f-var)))))

(defun 2x2m<2x2m (a b
                  c d

                  e f
                  g h)
  "Returns TRUE if both a/c and b/d are less than each of e/g and f/h."
  (and (2x2m<2x1v a b
                  c d

                  e
                  g)
       (2x2m<2x1v a b
                  c d

                  f
                  h)))

(defun unimodular? (a b
                    c d)
  "Returns TRUE if the determinant of the 2x2 matrix is ±1."
  (let ((det (- (* a d) (* b c))))
    (or (= det 1)
        (= det -1))))

(define-compiler-macro unimodular? (a b
                                    c d)
  `(let ((det (- (* ,a ,d) (* ,b ,c))))
     (or (= det 1)
         (= det -1))))

(define-compiler-macro 2x2m<2x2m (a b
                                  c d

                                  e f
                                  g h)
  "Returns T if both a/c and b/d are less than each of e/g and f/h."
  (let ((a-var (gensym "A"))
        (b-var (gensym "B"))
        (c-var (gensym "C"))
        (d-var (gensym "D")))
    `(let ((,a-var ,a)
           (,b-var ,b)
           (,c-var ,c)
           (,d-var ,d))
       (and (2x2m<2x1v ,a-var ,b-var
                       ,c-var ,d-var

                       ,e
                       ,g)
            (2x2m<2x1v ,a-var ,b-var
                       ,c-var ,d-var

                       ,f
                       ,h)))))

(defun disjoint? (a b
                  c d

                  e f
                  g h)
  "Returns TRUE if range [a/c, b/d] is disjoint from range [e/g, f/h]"
  (or (2x2m<2x2m a b
                 c d

                 e f
                 g h)
      (2x2m<2x2m e f
                 g h

                 a b
                 c d)))

(define-compiler-macro disjoint? (a b
                                  c d

                                  e f
                                  g h)
  (let ((a-var (gensym "A"))
        (b-var (gensym "B"))
        (c-var (gensym "C"))
        (d-var (gensym "D"))
        (e-var (gensym "E"))
        (f-var (gensym "F"))
        (g-var (gensym "G"))
        (h-var (gensym "H")))
    `(let ((,a-var ,a)
           (,b-var ,b)
           (,c-var ,c)
           (,d-var ,d)
           (,e-var ,e)
           (,f-var ,f)
           (,g-var ,g)
           (,h-var ,h))
       (or (2x2m<2x2m ,a-var ,b-var
                      ,c-var ,d-var

                      ,e-var ,f-var
                      ,g-var ,h-var)
           (2x2m<2x2m ,e-var ,f-var
                      ,g-var ,h-var

                      ,a-var ,b-var
                      ,c-var ,d-var)))))

(defun tensor-disjoint? (a b c d
                         e f g h)
  (disjoint? a c
             e g

             b d
             f h))

(defun 2x1-vector-vector-multiply (a b

                                   c
                                   d)
  (declare (type integer a b c d))
  (cl:+ (cl:* a c) (cl:* b d)))

(defun 2x2-matrix-vector-multiply (a b
                                   c d

                                   e
                                   f

                                   receiver)
  "(funcall receiver i j) where
[i]   [a b]   [e]
[j] = [c d] x [f]
"
  (declare (type integer a b c d e f))
  (funcall receiver
           (2x1-vector-vector-multiply a b e f)
           (2x1-vector-vector-multiply c d e f)))

(defun 2x2-matrix-multiply (a b
                            c d

                            e f
                            g h

                            receiver)
  (declare (type integer a b c d e f g h))
  "(funcall receiver i j k l) where
   [i j]   [a b]   [e f]
   [k l] = [c d] x [g h]
"
  (2x2-matrix-vector-multiply a b
                              c d

                              e
                              g
                              (lambda (i k)
                                (declare (integer i k))
                                (2x2-matrix-vector-multiply a b
                                                            c d

                                                            f
                                                            h
                                                            (lambda (j l)
                                                              (declare (integer j l))
                                                              (funcall receiver i j k l))))))

  ;; (funcall receiver
  ;;          (+ (* a e) (* b g)) (+ (* a f) (* b h))
  ;;          (+ (* c e) (* d g)) (+ (* c f) (* d h))))

(defun 2x2-matrix-tame-inverse (a b
                                c d
                                receiver)
  ;;
  ;; Inverse is 1/(- (* a d) (* b c)) * [ d -b]
  ;;                                    [-c  a]
  ;; Tame inverse omits the reciprocal of the determinant.
  "(funcall receiver i j k l) where
   [i j]   [ d -b]
   [k l] = [-c  a]"
  (declare (integer a b c d))
  (funcall receiver
           d    (cl:- b)
           (cl:- c)   a))

(defun 2mx2t-multiply (a b
                       c d

                       e f g h
                       i j k l

                       receiver)
  (declare (integer a b c d e f g h i j k l))
  ;; Multiply a 2x2 matrix by a 2x2x2 tensor yielding a 2x2x2 tensor
  (funcall receiver
           (cl:+ (cl:* a e) (cl:* b i)) (cl:+ (cl:* a f) (cl:* b j)) (cl:+ (cl:* a g) (cl:* b k)) (cl:+ (cl:* a h) (cl:* b l))
           (cl:+ (cl:* c e) (cl:* d i)) (cl:+ (cl:* c f) (cl:* d j)) (cl:+ (cl:* c g) (cl:* d k)) (cl:+ (cl:* c h) (cl:* d l))))

(defun 2tx2m-multiply-x (a b c d
                         e f g h

                         i j
                         k l

                         receiver)
  (declare (integer a b c d e f g h i j k l))
  ;; Multiply a 2x2x2 tensor by a 2x2 matrix in the x direction yielding a 2x2x2 tensor
  (funcall receiver
           (cl:+ (cl:* a i) (cl:* c k)) (cl:+ (cl:* b i) (cl:* d k)) (cl:+ (cl:* a j) (cl:* c l)) (cl:+ (cl:* b j) (cl:* d l))
           (cl:+ (cl:* e i) (cl:* g k)) (cl:+ (cl:* f i) (cl:* h k)) (cl:+ (cl:* e j) (cl:* g l)) (cl:+ (cl:* f j) (cl:* h l))))

(defun 2tx2m-multiply-y (a b c d
                         e f g h

                         i j
                         k l

                         receiver)
  ;; Multiply a 2x2x2 tensor by a 2x2 matrix in the y direction yielding a 2x2x2 tensor
  (declare (integer a b c d e f g h i j k l))
  (funcall receiver
           (cl:+ (cl:* a i) (cl:* b k)) (cl:+ (cl:* a j) (cl:* b l)) (cl:+ (cl:* c i) (cl:* d k)) (cl:+ (cl:* c j) (cl:* d l))
           (cl:+ (cl:* e i) (cl:* f k)) (cl:+ (cl:* e j) (cl:* f l)) (cl:+ (cl:* g i) (cl:* h k)) (cl:+ (cl:* g j) (cl:* h l))))

;;;           A
;;;      <0  =0  >0
;;;   <0 -1  -1   0
;;; B =0 -1   0   1
;;;   >0  0   1   1

(defun s (a b)
  (cond ((minusp a) (if (plusp b)
                           0
                           -1))
        ((plusp a) (if (minusp b)
                           0
                           1))
        ((minusp b) -1)
        ((plusp b) 1)
        (t 0)))

;; (defun sign (a b)
;;   (cond ((< a 0) (if (<= b 0)
;;                      -1
;;                      0))
;;         ((= a 0) (cond ((< b 0) -1)
;;                        ((= b 0) 0)
;;                        (t 1)))
;;         (t (if (< b 0)
;;                0
;;                1))))

(defun 2x2-matrix-range? (a b
                          c d)
  (let ((l (s a c))
        (r (s b d)))
    (and (cl:= l r)
         (not (cl:= r 0)))))

(defun 2x2x2-tensor-range? (a b c d
                            e f g h)
  (let ((i (s a e))
        (j (s b f))
        (k (s c g))
        (l (s d h)))
    (and (= i j)
         (= j k)
         (= k l)
         (not (= l 0)))))

;;;
;;; Evaluators for homographic functions
;;;

(defun evaluate-lft (a b
                     c d numerator denominator)
  "Evaluate the Linear Fractional Transformation (ax + b)/(cx + d) at x = numerator/denominator, returning the limit if the denominator evaluates to zero."
  (check-type a integer)
  (check-type b integer)
  (check-type c integer)
  (check-type d integer)
  (check-type numerator integer)
  (check-type denominator (integer 0 cl:*))
  (let ((result-numerator   (+ (* a numerator) (* b denominator)))
        (result-denominator (+ (* c numerator) (* d denominator))))
    (cond ((not (zerop result-denominator)) (/ result-numerator result-denominator))
          ((= (* a d) (* b c)) (cond ((not (zerop c)) (/ a c))
                                     ((not (zerop d)) (/ b d))
                                     ((or (not (zerop a)) (not (zerop b))) 'infinity)
                                     (t (error 'division-by-zero
                                               :operation 'evaluate-lft
                                               :operands (list a b c d numerator denominator)))))
          (t 'infinity))))

(defun evaluate-bilft (a b c d
                       e f g h m-num m-den n-num n-den)
  "Return lim x->m, y->n (axy + bx + cy + d)/(exy + fx + gy + h).
Return INFINITY if the value is infinite, or if it is 0/0 and the limit
depends on the direction of approach."
  (check-type a integer)
  (check-type b integer)
  (check-type c integer)
  (check-type d integer)
  (check-type e integer)
  (check-type f integer)
  (check-type g integer)
  (check-type h integer)
  (check-type m-num integer)
  (check-type m-den (integer 0 cl:*))
  (check-type n-num integer)
  (check-type n-den (integer 0 cl:*))
  (flet ((numerator-at (x-num x-den y-num y-den)
           (+ (* a x-num y-num) (* b x-num y-den) (* c x-den y-num) (* d x-den y-den)))
         (denominator-at (x-num x-den y-num y-den)
           (+ (* e x-num y-num) (* f x-num y-den) (* g x-den y-num) (* h x-den y-den))))
    (let ((result-numerator   (numerator-at   m-num m-den n-num n-den))
          (result-denominator (denominator-at m-num m-den n-num n-den)))
      (cond ((not (zerop result-denominator)) (/ result-numerator result-denominator))
            ((not (zerop result-numerator)) 'infinity)
            (t
             ;; 0/0.  Move away from M and N by small s and t, in
             ;; homogeneous coordinates so that this works at infinity.
             ;; The numerator and the denominator then both have the form
             ;; (x-term * s) + (y-term * t) + (xy-term * s * t).
             (let ((dm-num (if (zerop m-den) 0 1))
                   (dm-den (if (zerop m-den) 1 0))
                   (dn-num (if (zerop n-den) 0 1))
                   (dn-den (if (zerop n-den) 1 0)))
               (let ((num-x  (numerator-at   dm-num dm-den n-num  n-den))
                     (num-y  (numerator-at   m-num  m-den  dn-num dn-den))
                     (num-xy (numerator-at   dm-num dm-den dn-num dn-den))
                     (den-x  (denominator-at dm-num dm-den n-num  n-den))
                     (den-y  (denominator-at m-num  m-den  dn-num dn-den))
                     (den-xy (denominator-at dm-num dm-den dn-num dn-den)))
                 (cond ((not (= (* num-x den-y) (* num-y den-x))) 'infinity)
                       ((not (zerop den-x)) (/ num-x den-x))
                       ((not (zerop den-y)) (/ num-y den-y))
                       ((not (and (zerop num-x) (zerop num-y))) 'infinity)
                       ((not (zerop den-xy)) (/ num-xy den-xy))
                       ((not (zerop num-xy)) 'infinity)
                       (t (error 'division-by-zero))))))))))

;;;
;;; Formatters for lft equations
;;;

(defun format-term (stream coefficient variables &key initial-term)
  "Format a term like ' + 3x' or ' - 2y'."
  (check-type coefficient integer)
  (check-type variables (or null string))
  ;; If initial-term is true, then omit spaces around the sign and suppress
  ;; positive signs.  Used for printing initial terms.
  (unless (zerop coefficient)
    (format stream "~:[ ~:[+~;-~] ~;~:[~;-~]~]~[~;~:;~:*~d~]~:[~;1~]~@[~a~]"
            initial-term
            (minusp coefficient)
            (abs coefficient)
            (and (null variables) (= (abs coefficient) 1))
            variables)))

(defun format-term-list (stream coefficients variables &key suppress-parens)
  "Format a list of terms given a list of coefficients and variables."
  (labels ((l1 (coefficients variables)
             (cond ((null coefficients) (format stream "0"))
                   ((zerop (car coefficients)) (l1 (cdr coefficients) (cdr variables)))
                   ((or suppress-parens
                        (every #'zerop (cdr coefficients)))
                    (l2 coefficients variables t))
                   (t (format stream "(")
                      (l2 coefficients variables t)
                      (format stream ")"))))

           (l2 (coefficients variables initial-term)
             (unless (null coefficients)
               (format-term stream (car coefficients) (car variables) :initial-term initial-term)
               (l2 (cdr coefficients) (cdr variables) nil))))

    (l1 coefficients variables)))

(defparameter *print-lambdas* nil
  "If T, print λx. in the algebraic printout of a LFT.")

(defun format-lft-equation (stream a b
                                   c d)
  (when *print-lambdas* (format stream "λx."))
  (cond ((and (zerop c)
              (= d 1))
         (format-term-list stream (list a b) '("x" nil) :suppress-parens t))
        ((and (= c 1)
              (zerop d))
         (if (zerop a)
             (format stream "~d/x" b)
             (format stream "~d ~:[+~;-~] ~d/x" a (minusp b) (abs b))))
        (t
         (format-term-list stream (list a b) '("x" nil))
         (format stream "/")
         (format-term-list stream (list c d) '("x" nil)))))

(defun format-bilft-equation (stream a b c d
                                     e f g h)
  (when *print-lambdas* (format stream "λxy."))
  (if (and (zerop e)
           (zerop f)
           (zerop g)
           (= h 1))
      (format-term-list stream (list a b c d) '("xy" "x" "y" nil) :suppress-parens t)
      (progn
        (format-term-list stream (list a b c d) '("xy" "x" "y" nil))
        (format stream "/")
        (format-term-list stream (list e f g h) '("xy" "x" "y" nil)))))

;;;
;;; Instances of lft functions
;;;

(eval-when (:compile-toplevel :load-toplevel :execute)
(defclass lft ()
  ((a :initarg :a
      :initform (error "Required initarg :a omitted")
      :type integer)
   (b :initarg :b
      :initform (error "Required initarg :b omitted")
      :type integer)
   (c :initarg :c
      :initform (error "Required initarg :c omitted")
      :type integer)
   (d :initarg :d
      :initform (error "Required initarg :d omitted")
      :type integer))
  (:metaclass sb-mop:funcallable-standard-class))

(defgeneric funcall-lft (lft arg)
  (:method (lft (arg (eql 'infinity))) (evaluate-lft
                                        (slot-value lft 'a)
                                        (slot-value lft 'b)
                                        (slot-value lft 'c)
                                        (slot-value lft 'd)
                                        1 0))
  (:method (lft (arg integer)) (evaluate-lft
                                (slot-value lft 'a)
                                (slot-value lft 'b)
                                (slot-value lft 'c)
                                (slot-value lft 'd)
                                arg 1))
  (:method (lft (arg cl:rational)) (evaluate-lft
                                    (slot-value lft 'a)
                                    (slot-value lft 'b)
                                    (slot-value lft 'c)
                                    (slot-value lft 'd)
                                    (numerator arg) (denominator arg)))
  (:method (lft (arg single-float)) (funcall-lft lft (rational arg)))
  (:method (lft (arg double-float)) (funcall-lft lft (rational arg)))
  )

(defmethod initialize-instance :after ((instance lft) &rest initargs)
  (declare (ignore initargs))
  (sb-mop:set-funcallable-instance-function instance (lambda (arg) (funcall-lft instance arg))))
)

(defmethod print-object ((instance lft) stream)
  (if (and *print-readably*
           (eq (get-dispatch-macro-character #\# #\L)
               (symbol-function 'lft-reader)))
      (format stream "#L~s"
              (list (slot-value instance 'a)
                    (slot-value instance 'b)
                    (slot-value instance 'c)
                    (slot-value instance 'd)))
      (print-unreadable-object (instance stream :type t)
        (format-lft-equation
         stream
         (slot-value instance 'a)
         (slot-value instance 'b)
         (slot-value instance 'c)
         (slot-value instance 'd)))))

(eval-when (:compile-toplevel :load-toplevel :execute)
(defclass bilft ()
  ((a :initarg :a
      :initform (error "Required initarg :a omitted")
      :type integer)
   (b :initarg :b
      :initform (error "Required initarg :b omitted")
      :type integer)
   (c :initarg :c
      :initform (error "Required initarg :c omitted")
      :type integer)
   (d :initarg :d
      :initform (error "Required initarg :d omitted")
      :type integer)
   (e :initarg :e
      :initform (error "Required initarg :e omitted")
      :type integer)
   (f :initarg :f
      :initform (error "Required initarg :f omitted")
      :type integer)
   (g :initarg :g
      :initform (error "Required initarg :g omitted")
      :type integer)
   (h :initarg :h
      :initform (error "Required initarg :h omitted")
      :type integer))
  (:metaclass sb-mop:funcallable-standard-class))

(defgeneric funcall-bilft (bilft x y)
  (:method (bilft (x (eql 'infinity)) (y (eql 'infinity)))
    (evaluate-bilft
     (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
     (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)
     1 0 1 0))
  (:method (bilft (x (eql 'infinity)) (y integer))
    (evaluate-bilft
     (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
     (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)
     1 0 y 1))
  (:method (bilft (x (eql 'infinity)) (y cl:rational))
    (evaluate-bilft
     (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
     (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)
     1 0 (numerator y) (denominator y)))
  (:method (bilft (x integer) (y (eql 'infinity)))
    (evaluate-bilft
     (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
     (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)
     x 1 1 0))
  (:method (bilft (x integer) (y integer))
    (evaluate-bilft
     (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
     (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)
     x 1 y 1))
  (:method (bilft (x integer) (y cl:rational))
    (evaluate-bilft
     (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
     (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)
     x 1 (numerator y) (denominator y)))
  (:method (bilft (x cl:rational) (y (eql 'infinity)))
    (evaluate-bilft
     (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
     (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)
     (numerator x) (denominator x) 1 0))
  (:method (bilft (x cl:rational) (y integer))
    (evaluate-bilft
     (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
     (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)
     (numerator x) (denominator x) y 1))
  (:method (bilft (x cl:rational) (y cl:rational))
    (evaluate-bilft
     (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
     (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)
     (numerator x) (denominator x) (numerator y) (denominator y)))
  (:method (bilft (x single-float) y)
    (funcall bilft (rational x) y))
  (:method (bilft (x double-float) y)
    (funcall bilft (rational x) y))
  (:method (bilft x (y single-float))
    (funcall bilft x (rational y)))
    (:method (bilft x (y double-float))
    (funcall bilft x (rational y))))

(defmethod initialize-instance :after ((instance bilft) &rest initargs)
  (declare (ignore initargs))
  (sb-mop:set-funcallable-instance-function instance (lambda (x y) (funcall-bilft instance x y))))
)

(defmethod print-object ((instance bilft) stream)
  (print-unreadable-object (instance stream :type t)
    (format-bilft-equation
     stream
     (slot-value instance 'a)
     (slot-value instance 'b)
     (slot-value instance 'c)
     (slot-value instance 'd)
     (slot-value instance 'e)
     (slot-value instance 'f)
     (slot-value instance 'g)
     (slot-value instance 'h))))

;;;
;;; Constructors
;;;

(eval-when (:compile-toplevel :load-toplevel :execute)

(defparameter *reduce-to-lowest* nil
  "If T, use the GCD to reduce the coefficients of a LFT to lowest terms.")

(defun common-powers-of-two (bits)
  "Return the number of trailing zero bits in the non-zero integer BITS.
If BITS is the LOGIOR of several integers, this is the exponent of the
largest power of two that divides all of them."
  (cl:- (integer-length (logand bits (cl:- bits))) 1))

(defun canonicalize-lft-coefficients (a b
                                      c d receiver)
  "Call RECEIVER on coefficients that represent the same LFT, with the
sign chosen so that the denominator does not start with a negative
coefficient, and with common factors removed: all of them if
*REDUCE-TO-LOWEST* is true, otherwise only the powers of two."
  (if (or (minusp c)
          (and (cl:zerop c)
               (minusp d)))
      (canonicalize-lft-coefficients (cl:- a) (cl:- b)
                                     (cl:- c) (cl:- d) receiver)
      (let ((bits (logior a b c d)))
        (cond ((cl:zerop bits)
               (funcall receiver
                        a b
                        c d))
              (*reduce-to-lowest*
               (let ((gcd (gcd a b c d)))
                 (funcall receiver
                          (cl:/ a gcd) (cl:/ b gcd)
                          (cl:/ c gcd) (cl:/ d gcd))))
              ((oddp bits)
               (funcall receiver
                        a b
                        c d))
              (t
               ;; Shift once.  Halving repeatedly copies every
               ;; coefficient once for each power of two.
               (let ((shift (cl:- (common-powers-of-two bits))))
                 (funcall receiver
                          (ash a shift) (ash b shift)
                          (ash c shift) (ash d shift))))))))

(defun %make-lft (a b c d)
  (canonicalize-lft-coefficients
   a b
   c d
   (lambda (a* b*
            c* d*)
     (make-instance 'lft
                    :a a* :b b*
                    :c c* :d d*))))

(defun make-lft (a b c d)
  (etypecase a
    (single-float (make-lft (rational a) b c d))
    (double-float (make-lft (rational a) b c d))
    (integer
     (etypecase b
       (single-float (make-lft a (rational b) c d))
       (double-float (make-lft a (rational b) c d))
       (integer
        (etypecase c
          (single-float (make-lft a b (rational c) d))
          (double-float (make-lft a b (rational c) d))
          (integer
           (etypecase d
             (single-float (make-lft a b c (rational d)))
             (double-float (make-lft a b c (rational d)))
             (integer (%make-lft a b
                                 c d))
             (cl:rational (make-lft (* a (denominator d)) (* b (denominator d))
                                    (* c (denominator d)) (numerator d)))))
          (cl:rational (make-lft (* a (denominator c)) (* b (denominator c))
                                 (numerator c)         (* d (denominator c))))))
       (cl:rational (make-lft (* a (denominator b)) (numerator b)
                              (* c (denominator b)) (* d (denominator b))))))
    (cl:rational (make-lft (numerator a)         (* b (denominator a))
                           (* c (denominator a)) (* d (denominator a))))))

(defun list->lft (coefficients)
  ;;(check-type coefficients (cons integer (cons integer (cons integer (cons integer null)))))
  (apply #'make-lft coefficients))

(defun lft-reader (stream subchar arg)
  (declare (ignore subchar arg))
  (list->lft (read stream t nil t)))
) ;; eval-when

(defparameter lft-identity
  (if (boundp 'lft-identity)
      lft-identity
      (make-lft 1 0
                0 1)))

(defparameter lft-negate
  (if (boundp 'lft-negate)
      lft-negate
      (make-lft -1 0
                0  1)))

(defmethod negate ((lft lft))
  (funcall lft-negate lft))

(defparameter lft-reciprocal
  (if (boundp 'lft-reciprocal)
      lft-reciprocal
      (make-lft 0 1
                1 0)))

(defmethod reciprocal ((lft lft))
  (funcall lft-reciprocal lft))

(eval-when (:compile-toplevel :load-toplevel :execute)

(defun canonicalize-bilft-coefficients (a b c d e f g h receiver)
  "Like CANONICALIZE-LFT-COEFFICIENTS, but for the coefficients of a BILFT."
  (if (or (minusp e)
          (and (cl:zerop e)
               (or (minusp f)
                   (and (cl:zerop f)
                        (or (minusp g)
                            (and (cl:zerop g)
                                 (minusp h)))))))
      (canonicalize-bilft-coefficients (cl:- a) (cl:- b) (cl:- c) (cl:- d)
                                       (cl:- e) (cl:- f) (cl:- g) (cl:- h) receiver)
      (let ((bits (logior a b c d e f g h)))
        (cond ((cl:zerop bits)
               (funcall receiver
                        a b c d
                        e f g h))
              (*reduce-to-lowest*
               (let ((gcd (gcd a b c d e f g h)))
                 (funcall receiver
                          (cl:/ a gcd) (cl:/ b gcd) (cl:/ c gcd) (cl:/ d gcd)
                          (cl:/ e gcd) (cl:/ f gcd) (cl:/ g gcd) (cl:/ h gcd))))
              ((oddp bits)
               (funcall receiver
                        a b c d
                        e f g h))
              (t
               (let ((shift (cl:- (common-powers-of-two bits))))
                 (funcall receiver
                          (ash a shift) (ash b shift) (ash c shift) (ash d shift)
                          (ash e shift) (ash f shift) (ash g shift) (ash h shift))))))))

(defun %make-bilft (a b c d
                    e f g h)
  (canonicalize-bilft-coefficients
   a b c d
   e f g h
   (lambda (a* b* c* d*
            e* f* g* h*)
     (make-instance 'bilft
                    :a a* :b b* :c c* :d d*
                    :e e* :f f* :g g* :h h*))))

(defun make-bilft (a b c d
                   e f g h)
  (etypecase a
    (single-float (make-bilft (rational a) b c d e f g h))
    (double-float (make-bilft (rational a) b c d e f g h))
    (integer
     (etypecase b
       (single-float (make-bilft a (rational b) c d e f g h))
       (double-float (make-bilft a (rational b) c d e f g h))
       (integer
        (etypecase c
          (single-float (make-bilft a b (rational c) d e f g h))
          (double-float (make-bilft a b (rational c) d e f g h))
          (integer
           (etypecase d
             (single-float (make-bilft a b c (rational d) e f g h))
             (double-float (make-bilft a b c (rational d) e f g h))
             (integer
              (etypecase e
                (single-float (make-bilft a b c d (rational e) f g h))
                (double-float (make-bilft a b c d (rational e) f g h))
                (integer
                 (etypecase f
                   (single-float (make-bilft a b c d e (rational f) g h))
                   (double-float (make-bilft a b c d e (rational f) g h))
                   (integer
                    (etypecase g
                      (single-float (make-bilft a b c d e f (rational g) h))
                      (double-float (make-bilft a b c d e f (rational g) h))
                      (integer
                       (etypecase h
                         (single-float (make-bilft a b c d e f g (rational h)))
                         (double-float (make-bilft a b c d e f g (rational h)))
                         (integer
                          (%make-bilft a b c d
                                       e f g h))
                         (cl:rational
                          (make-bilft
                           (* a (denominator h)) (* b (denominator h)) (* c (denominator h)) (* d (denominator h))
                           (* e (denominator h)) (* f (denominator h)) (* g (denominator h)) (numerator h)))))
                      (cl:rational
                       (make-bilft
                        (* a (denominator g)) (* b (denominator g)) (* c (denominator g)) (* d (denominator g))
                        (* e (denominator g)) (* f (denominator g)) (numerator g)         (* h (denominator g))))))
                   (cl:rational
                    (make-bilft
                     (* a (denominator f)) (* b (denominator f)) (* c (denominator f)) (* d (denominator f))
                     (* e (denominator f)) (numerator f)         (* g (denominator f)) (* h (denominator f))))))
                (cl:rational
                 (make-bilft
                  (* a (denominator e)) (* b (denominator e)) (* c (denominator e)) (* d (denominator e))
                  (numerator e)         (* f (denominator e)) (* g (denominator e)) (* h (denominator e))))))
             (cl:rational
              (make-bilft
               (* a (denominator d)) (* b (denominator d)) (* c (denominator d)) (numerator d)
               (* e (denominator d)) (* f (denominator d)) (* g (denominator d)) (* h (denominator d))))))
          (cl:rational
           (make-bilft
            (* a (denominator c)) (* b (denominator c)) (numerator c) (* d (denominator c))
            (* e (denominator c)) (* f (denominator c)) (* g (denominator c)) (* h (denominator c))))))
       (cl:rational
        (make-bilft
         (* a (denominator b)) (numerator b)         (* c (denominator b)) (* d (denominator b))
         (* e (denominator b)) (* f (denominator b)) (* g (denominator b)) (* h (denominator b))))))
    (cl:rational
     (make-bilft
      (numerator a)         (* b (denominator a)) (* c (denominator a)) (* d (denominator a))
      (* e (denominator a)) (* f (denominator a)) (* g (denominator a)) (* h (denominator a))))))
) ;; End EVAL-WHEN

;;;
;;; Functions that need access to the coefficients
;;;

(defun inverse-lft (hf)
  (check-type hf lft)
  (let ((a (slot-value hf 'a))
        (b (slot-value hf 'b))
        (c (slot-value hf 'c))
        (d (slot-value hf 'd)))
    (2x2-matrix-tame-inverse a b
                             c d
                             #'%make-lft)))

(defmethod inverse ((function lft))
  (inverse-lft function))

(defun compose-lft-lft (left right)
  (check-type left lft)
  (check-type right lft)
  (let ((a (slot-value left 'a))
        (b (slot-value left 'b))
        (c (slot-value left 'c))
        (d (slot-value left 'd))

        (e (slot-value right 'a))
        (f (slot-value right 'b))
        (g (slot-value right 'c))
        (h (slot-value right 'd)))
    (2x2-matrix-multiply a b
                         c d

                         e f
                         g h
                         #'%make-lft)))

(defmethod compose2 ((left lft) (right lft))
  (compose-lft-lft left right))

(defmethod funcall-lft (lft (arg lft))
  (compose-lft-lft lft arg))

(defun transpose-bilft (bihf)
  (check-type bihf bilft)
  (let ((a (slot-value bihf 'a))
        (b (slot-value bihf 'b))
        (c (slot-value bihf 'c))
        (d (slot-value bihf 'd))
        (e (slot-value bihf 'e))
        (f (slot-value bihf 'f))
        (g (slot-value bihf 'g))
        (h (slot-value bihf 'h)))
    (make-instance 'bilft
                   :a a :b c :c b :d d
                   :e e :f g :g f :h h)))

(defun compose-lft-bilft (left right)
  (check-type left lft)
  (check-type right bilft)
  (let ((a (slot-value left 'a))
        (b (slot-value left 'b))
        (c (slot-value left 'c))
        (d (slot-value left 'd))

        (i (slot-value right 'a))
        (j (slot-value right 'b))
        (k (slot-value right 'c))
        (l (slot-value right 'd))
        (m (slot-value right 'e))
        (n (slot-value right 'f))
        (o (slot-value right 'g))
        (p (slot-value right 'h)))
    (2mx2t-multiply a b
                    c d

                    i j k l
                    m n o p
                    #'%make-bilft)))

(defmethod funcall-lft (lft (arg bilft))
  (compose-lft-bilft lft arg))

(defun compose-bilft-lft-x (left right)
  (check-type left bilft)
  (check-type right lft)
  (let ((a (slot-value left 'a))
        (b (slot-value left 'b))
        (c (slot-value left 'c))
        (d (slot-value left 'd))
        (e (slot-value left 'e))
        (f (slot-value left 'f))
        (g (slot-value left 'g))
        (h (slot-value left 'h))

        (i (slot-value right 'a))
        (j (slot-value right 'b))
        (k (slot-value right 'c))
        (l (slot-value right 'd)))
    (2tx2m-multiply-x a b c d
                      e f g h

                      i j
                      k l

                      #'%make-bilft)))

(defun compose-bilft-lft-y (left right)
  (check-type left bilft)
  (check-type right lft)
  (let ((a (slot-value left 'a))
        (b (slot-value left 'b))
        (c (slot-value left 'c))
        (d (slot-value left 'd))
        (e (slot-value left 'e))
        (f (slot-value left 'f))
        (g (slot-value left 'g))
        (h (slot-value left 'h))

        (i (slot-value right 'a))
        (j (slot-value right 'b))
        (k (slot-value right 'c))
        (l (slot-value right 'd)))
    (2tx2m-multiply-y a b c d
                      e f g h

                      i j
                      k l

                      #'%make-bilft)))

(defmethod negate ((bilft bilft))
  (funcall lft-negate bilft))

(defmethod reciprocal ((bilft bilft))
  (funcall lft-reciprocal bilft))

(defgeneric range? (object)
  (:method ((object lft))
    (2x2-matrix-range? (slot-value object 'a) (slot-value object 'b)
                       (slot-value object 'c) (slot-value object 'd)))
  (:method ((object bilft))
    (2x2x2-tensor-range?
     (slot-value object 'a) (slot-value object 'b) (slot-value object 'c) (slot-value object 'd)
     (slot-value object 'e) (slot-value object 'f) (slot-value object 'g) (slot-value object 'h))))

(defun pole-negative-p (lft)
  (check-type lft lft)
  (if (plusp (slot-value lft 'c))
      (not (minusp (slot-value lft 'd)))
      ;; by canonicalization, c cannot be negative, so c must be zero
      (plusp (slot-value lft 'd))))

(defun poles-negative-p (bilft)
  (check-type bilft bilft)
  (and (plusp (slot-value bilft 'e))
       (not (minusp (slot-value bilft 'f)))
       (not (minusp (slot-value bilft 'g)))
       (not (minusp (slot-value bilft 'h)))))

(defun bilft-disjoint? (bilft)
  (tensor-disjoint?
   (slot-value bilft 'a) (slot-value bilft 'b) (slot-value bilft 'c) (slot-value bilft 'd)
   (slot-value bilft 'e) (slot-value bilft 'f) (slot-value bilft 'g) (slot-value bilft 'h)))

(defgeneric exact-constant-value (object)
  (:documentation
   "If OBJECT (an LFT or BILFT) already represents an exact constant
value, regardless of its free variable(s) -- i.e. every numerator
corner coefficient is equal, and every denominator corner coefficient
is equal, or every numerator coefficient is zero -- return that constant
value as a rational. Otherwise return NIL.

This degenerate, variable-independent shape arises when
REFINE-LFT-STREAM/REFINE-LEFT/REFINE-RIGHT substitute x = infinity for
the final term of an exhausted (exact-rational) stream: composing
anything with that substitution collapses the dependence on the
now-exhausted variable, and once every one of a stream's or a
binary-expression's variables has been exhausted this way the result
no longer depends on any input at all. TRY-DECOMPOSE-DIGIT and
TRY-DECOMPOSE-SIGN special-case this value directly instead of
attempting further (impossible) refinement, which would otherwise
either error or loop forever making no progress.")
  (:method ((object lft))
    (let ((a (slot-value object 'a))
          (b (slot-value object 'b))
          (c (slot-value object 'c))
          (d (slot-value object 'd)))
      ;; Either x has a zero coefficient above and below, or this is
      ;; the (ax + a)/(cx + c) produced by REFINE-LFT-STREAM.
      (if (and (zerop a) (zerop b) (not (minusp d)))
          ;; C and D are not negative, by canonicalization and the test
          ;; above, and not both zero, so this is zero for every x.
          0
          (and (or (and (zerop a) (zerop c))
                   (and (= a b) (= c d)))
               (not (zerop d))
               (/ b d)))))
  (:method ((object bilft))
    (let ((a (slot-value object 'a))
          (b (slot-value object 'b))
          (c (slot-value object 'c))
          (d (slot-value object 'd))
          (e (slot-value object 'e))
          (f (slot-value object 'f))
          (g (slot-value object 'g))
          (h (slot-value object 'h)))
      (if (and (zerop a) (zerop b) (zerop c) (zerop d)
               (not (or (minusp e) (minusp f) (minusp g) (minusp h))))
          ;; An exact zero times something.  The other operand may be
          ;; irrational, so E, F, G, and H need never become equal.
          0
          (and (= a b c d) (= e f g h) (not (zerop h)) (/ d h))))))

(defgeneric exact-infinity? (object)
  (:documentation
   "True if OBJECT (an LFT or BILFT) is infinite regardless of its free
variable(s).  This is the counterpart of EXACT-CONSTANT-VALUE for a value
that is not a rational.")
  (:method ((object lft))
    (and (zerop (slot-value object 'c))
         (zerop (slot-value object 'd))
         (not (zerop (slot-value object 'b)))))
  (:method ((object bilft))
    (and (zerop (slot-value object 'e))
         (zerop (slot-value object 'f))
         (zerop (slot-value object 'g))
         (zerop (slot-value object 'h))
         ;; The numerator must not be zero anywhere.  Its coefficients
         ;; need not be equal, because dividing an irrational by an
         ;; exact zero gives an infinity too.
         (or (and (plusp (slot-value object 'a)) (plusp (slot-value object 'b))
                  (plusp (slot-value object 'c)) (plusp (slot-value object 'd)))
             (and (minusp (slot-value object 'a)) (minusp (slot-value object 'b))
                  (minusp (slot-value object 'c)) (minusp (slot-value object 'd)))))))

;;;
;;; Workhorse functions
;;;

(defun lft-zero-p (lft if-always-zero if-never-zero if-sometimes-zero)
  (check-type lft lft)
  (let ((value (exact-constant-value lft)))
    (cond
      ;; Degenerate exact-constant LFT (see EXACT-CONSTANT-VALUE): the
      ;; ordinary A/B/C/D sign tests below can never resolve this shape
      ;; (A and C are both zero, so neither "always" nor "never" branch
      ;; matches), which would otherwise loop forever refining a stream
      ;; with no digits left. Decide directly from the known value.
      (value (if (cl:zerop value) (funcall if-always-zero) (funcall if-never-zero)))
      ((and (zerop (slot-value lft 'a))
            (zerop (slot-value lft 'b))
            (or (plusp (slot-value lft 'c))
                (plusp (slot-value lft 'd))))
       (funcall if-always-zero))
      ((and (not (minusp (slot-value lft 'd)))
            (or (and (plusp (slot-value lft 'a))
                     (plusp (slot-value lft 'b)))
                (and (minusp (slot-value lft 'a))
                     (minusp (slot-value lft 'b)))))
       (funcall if-never-zero))
      (t (funcall if-sometimes-zero)))))

(defun lft-minus-p (lft if-always-minus if-never-minus if-unknown)
  (check-type lft lft)
  (let ((value (exact-constant-value lft)))
    (cond
      ;; See LFT-ZERO-P's identical rationale for this special case.
      (value (if (cl:minusp value) (funcall if-always-minus) (funcall if-never-minus)))
      ((minusp (slot-value lft 'd)) (funcall if-unknown))
      ((and (minusp (slot-value lft 'a))
            (minusp (slot-value lft 'b)))
       (funcall if-always-minus))
      ((and (not (minusp (slot-value lft 'a)))
            (not (minusp (slot-value lft 'b))))
       (funcall if-never-minus))
      (t (funcall if-unknown)))))

(defun lft-plus-p (lft if-always-plus if-never-plus if-unknown)
  (check-type lft lft)
  (let ((value (exact-constant-value lft)))
    (cond
      ;; See LFT-ZERO-P's identical rationale for this special case.
      (value (if (cl:plusp value) (funcall if-always-plus) (funcall if-never-plus)))
      ((minusp (slot-value lft 'd)) (funcall if-unknown))
      ((and (plusp (slot-value lft 'a))
            (plusp (slot-value lft 'b)))
       (funcall if-always-plus))
      ((and (not (plusp (slot-value lft 'a)))
            (not (plusp (slot-value lft 'b))))
       (funcall if-never-plus))
      (t (funcall if-unknown)))))

(defun lft-non-negative-p (lft if-non-negative if-never-non-negative if-unknown)
  (check-type lft lft)
  (let ((value (exact-constant-value lft)))
    (cond
      ;; See LFT-ZERO-P's identical rationale for this special case.
      (value (if (cl:minusp value) (funcall if-never-non-negative) (funcall if-non-negative)))
      ((minusp (slot-value lft 'd)) (funcall if-unknown))
      ((and (not (minusp (slot-value lft 'a)))
            (not (minusp (slot-value lft 'b))))
       (funcall if-non-negative))
      ((and (minusp (slot-value lft 'a))
            (minusp (slot-value lft 'b)))
       (funcall if-never-non-negative))
      (t (funcall if-unknown)))))

(defun lft-less-than-rat (lft rat if-less-than if-not-less-than if-unknown)
  (check-type lft lft)
  (let ((value (exact-constant-value lft)))
    (cond
      ;; See LFT-ZERO-P's identical rationale for this special case.
      (value (if (cl:< value rat) (funcall if-less-than) (funcall if-not-less-than)))
      ((minusp (slot-value lft 'd)) (funcall if-unknown))
      ((and (plusp (slot-value lft 'c))
            ;; a/c < n/d , ad < nc
            (cl:< (cl:* (slot-value lft 'a) (cl:denominator rat))
                  (cl:* (slot-value lft 'c) (cl:numerator rat)))
            (plusp (slot-value lft 'd))
            (cl:< (cl:* (slot-value lft 'b) (cl:denominator rat))
                  (cl:* (slot-value lft 'd) (cl:numerator rat))))
       (funcall if-less-than))
      ((and (not (cl:< (cl:* (slot-value lft 'a) (cl:denominator rat))
                       (cl:* (slot-value lft 'c) (cl:numerator rat))))
            (not (cl:< (cl:* (slot-value lft 'b) (cl:denominator rat))
                       (cl:* (slot-value lft 'd) (cl:numerator rat)))))
       (funcall if-not-less-than))
      (t (funcall if-unknown)))))

(defun lft-greater-than-rat (lft rat if-greater-than if-not-greater-than if-unknown)
  (check-type lft lft)
  (let ((value (exact-constant-value lft)))
    (cond
      ;; See LFT-ZERO-P's identical rationale for this special case.
      (value (if (cl:> value rat) (funcall if-greater-than) (funcall if-not-greater-than)))
      ((minusp (slot-value lft 'd)) (funcall if-unknown))
      ((and (cl:> (cl:* (slot-value lft 'a) (cl:denominator rat))
                  (cl:* (slot-value lft 'c) (cl:numerator rat)))
            (cl:> (cl:* (slot-value lft 'b) (cl:denominator rat))
                  (cl:* (slot-value lft 'd) (cl:numerator rat))))
       (funcall if-greater-than))
      ((and (cl:<= (cl:* (slot-value lft 'a) (cl:denominator rat))
                   (cl:* (slot-value lft 'c) (cl:numerator rat)))
            (cl:<= (cl:* (slot-value lft 'b) (cl:denominator rat))
                   (cl:* (slot-value lft 'd) (cl:numerator rat))))
       (funcall if-not-greater-than))
      (t (funcall if-unknown)))))

(defun lft-add-rat (rat)
  (make-lft 1 rat
            0 1))

(defun lft-subtract-rat (rat)
  (make-lft 1 (- rat)
            0 1))

(defun lft-multiply-by-rat (rat)
  (make-lft rat 0
            0   1))

(defun lft-divide-by-rat (rat)
  (make-lft 1 0
            0 rat))

(defmethod add2 ((left lft) (right cl:rational))
  (funcall (lft-add-rat right) left))

(defmethod add2 ((left cl:rational) (right lft))
  (funcall (lft-add-rat left) right))

(defmethod cube ((x lft))
  (compose x (compose x x)))

(defmethod expt ((base lft) (exponent integer))
  (cond ((zerop exponent) lft-identity)
        ((minusp exponent) (expt (inverse base) (- exponent)))
        ((evenp exponent) (let ((half (expt base (/ exponent 2))))
                            (compose half half)))
        (t (compose base (expt base (1- exponent))))))

(defmethod multiply2 ((left lft) (right cl:rational))
  (funcall (lft-multiply-by-rat right) left))

(defmethod multiply2 ((left cl:rational) (right lft))
  (funcall (lft-multiply-by-rat left) right))

(defmethod square ((x lft))
  (compose x x))

(defun lft-truncate (lft if-success if-failure)
  (check-type lft lft)
  (let ((a (slot-value lft 'a))
        (c (slot-value lft 'c))
        (d (slot-value lft 'd)))
    (cond
      ;; A = C = 0 means (a*x+b)/(c*x+d) = b/d for every x -- an exact
      ;; constant that TRUNCATE(A,C) could not even compute (division by
      ;; zero). See LFT->DOUBLE's identical special case for why this
      ;; arises (REFINE-LFT-STREAM substituting x=infinity into the final
      ;; term of a terminating stream) and why it must be handled here to
      ;; avoid looping forever refining a stream with no digits left.
      ((and (cl:zerop a) (cl:zerop c))
       (if (cl:zerop d)
           (funcall if-failure)
           (let ((digit (cl:truncate (slot-value lft 'b) d)))
             (funcall if-success digit (- lft digit)))))
      ((and (plusp c) (plusp d))
       (let ((t1 (cl:truncate a c))
             (t2 (cl:truncate (slot-value lft 'b) d)))
         (if (cl:= t1 t2)
             (funcall if-success t1 (- lft t1))
             (funcall if-failure))))
      (t (funcall if-failure)))))

(defun lft->single (lft if-success if-failure)
  (check-type lft lft)
  (let ((a (slot-value lft 'a))
        (b (slot-value lft 'b))
        (c (slot-value lft 'c))
        (d (slot-value lft 'd)))
    (cond
      ;; See LFT->DOUBLE's identical special case.
      ((and (zerop a) (zerop c))
       (if (zerop d)
           (funcall if-failure)
           (funcall if-success (coerce (/ b d) 'single-float))))
      ((and (plusp c) (plusp d))
       (let ((s1 (coerce (/ a c) 'single-float))
             (s2 (coerce (/ b d) 'single-float)))
         (if (= s1 s2)
             (funcall if-success s1)
             (funcall if-failure))))
      (t (funcall if-failure)))))

(defun lft->double (lft if-success if-failure)
  (check-type lft lft)
  (let ((a (slot-value lft 'a))
        (b (slot-value lft 'b))
        (c (slot-value lft 'c))
        (d (slot-value lft 'd)))
    (cond
      ;; When A and C are both zero, (a*x+b)/(c*x+d) = b/d for every x --
      ;; the LFT is already an exact constant, regardless of the sign of
      ;; D or the usual C>0/D>0 bracketing requirement below. This case
      ;; arises when REFINE-LFT-STREAM substitutes x=infinity into the
      ;; final term of a terminating (exact-rational) stream; without
      ;; this branch, LFT->DOUBLE rejects the already-resolved constant
      ;; and asks for another refinement, which has no further digits to
      ;; give and degenerates the LFT to all-zero coefficients, looping
      ;; forever.
      ((and (zerop a) (zerop c))
       (if (zerop d)
           (funcall if-failure)
           (funcall if-success (coerce (/ b d) 'double-float))))
      ((and (plusp c) (plusp d))
       (let ((d1 (coerce (/ a c) 'double-float))
             (d2 (coerce (/ b d) 'double-float)))
         (if (= d1 d2)
             (funcall if-success d1)
             (funcall if-failure))))
      (t (funcall if-failure)))))

(defun bilft-minus-p (bilft if-minus if-plus if-unknown)
  (check-type bilft bilft)
  (if (poles-negative-p bilft)
      (let ((bound-a (funcall bilft 0 0))
            (bound-b (funcall bilft 0 'infinity))
            (bound-c (funcall bilft 'infinity 0))
            (bound-d (funcall bilft 'infinity 'infinity)))
        (if (and (numberp bound-a)
                 (numberp bound-b)
                 (numberp bound-c)
                 (numberp bound-d))
            (cond ((and (or (minusp bound-a) (minusp bound-b) (minusp bound-c) (minusp bound-d))
                        (not (plusp bound-a))
                        (not (plusp bound-b))
                        (not (plusp bound-c))
                        (not (plusp bound-d)))
                   (funcall if-minus))
                  ((and (or (plusp bound-a) (plusp bound-b) (plusp bound-c) (plusp bound-d))
                        (not (minusp bound-a))
                        (not (minusp bound-b))
                        (not (minusp bound-c))
                        (not (minusp bound-d)))
                   (funcall if-plus))
                  (t (funcall if-unknown)))
            (funcall if-unknown)))
      (funcall if-unknown)))

(defun bilft-zero-p (bilft if-zero if-not-zero if-unknown)
  (check-type bilft bilft)
  (if (poles-negative-p bilft)
      (let ((bound-a (funcall bilft 0 0))
            (bound-b (funcall bilft 0 'infinity))
            (bound-c (funcall bilft 'infinity 0))
            (bound-d (funcall bilft 'infinity 'infinity)))
        (cond ((and (numberp bound-a) (zerop bound-a)
                    (numberp bound-b) (zerop bound-b)
                    (numberp bound-c) (zerop bound-c)
                    (numberp bound-d) (zerop bound-d))
               (funcall if-zero))
              ((or (and (numberp bound-a) (plusp bound-a)
                        (numberp bound-b) (plusp bound-b)
                        (numberp bound-c) (plusp bound-c)
                        (numberp bound-d) (plusp bound-d))
                   (and (numberp bound-a) (minusp bound-a)
                        (numberp bound-b) (minusp bound-b)
                        (numberp bound-c) (minusp bound-c)
                        (numberp bound-d) (minusp bound-d)))
               (funcall if-not-zero))
              (t (funcall if-unknown))))
      (funcall if-unknown)))

(defparameter bilft-add
  (if (boundp 'bilft-add)
      bilft-add
      (make-bilft 0 1 1 0
                  0 0 0 1)))

(defun bilft-add (left right)
  (funcall bilft-add left right))

(defparameter bilft-multiply
  (if (boundp 'bilft-multiply)
      bilft-multiply
      (make-bilft 1 0 0 0
                  0 0 0 1)))

(defun bilft-multiply (left right)
  (funcall bilft-multiply left right))

(defmethod add2 ((left lft) (right lft))
  (compose-bilft-lft-x
   (compose-bilft-lft-y
    bilft-add
    right)
   left))

(defmethod multiply2 ((left lft) (right lft))
  (compose-bilft-lft-x
   (compose-bilft-lft-y
    bilft-multiply
    right)
   left))

(defmethod add2 ((left cl:rational) (right bilft))
  (compose-lft-bilft (lft-add-rat left) right))

(defmethod add2 ((left bilft) (right cl:rational))
  (compose-lft-bilft (lft-add-rat right) left))

(defmethod multiply2 ((left cl:rational) (right bilft))
  (compose-lft-bilft (lft-multiply-by-rat left) right))

(defmethod multiply2 ((left bilft) (right cl:rational))
  (compose-lft-bilft (lft-multiply-by-rat right) left))

(defun bilft-truncate (bilft if-success if-failure)
  (check-type bilft bilft)
  (if (and (plusp (slot-value bilft 'e))
           (plusp (slot-value bilft 'f))
           (plusp (slot-value bilft 'g))
           (plusp (slot-value bilft 'h)))
      (let ((t1 (cl:truncate (slot-value bilft 'a) (slot-value bilft 'e)))
            (t2 (cl:truncate (slot-value bilft 'b) (slot-value bilft 'f)))
            (t3 (cl:truncate (slot-value bilft 'c) (slot-value bilft 'g)))
            (t4 (cl:truncate (slot-value bilft 'd) (slot-value bilft 'h))))
        (if (cl:= t1 t2 t3 t4)
            (funcall if-success t1 (- bilft t1))
            (funcall if-failure)))
      (funcall if-failure)))
