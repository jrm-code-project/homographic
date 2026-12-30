;;; -*- Lisp -*-

;;; Helpers shared by the test files, chiefly a guard that turns a hang
;;; into an ordinary test failure.

(in-package "LFT-TESTS")

(defparameter *hang-timeout* 1
  "Seconds a guarded computation may run before it is deemed to hang.
Correct answers to the computations in this file take milliseconds.")

(defun call-with-hang-guard (thunk)
  "Return the value of calling THUNK.  If it does not finish within
*HANG-TIMEOUT* seconds return :HANG, if it exhausts the stack or heap
return :STORAGE-EXHAUSTED, and if it signals an ERROR return the
condition object.  This lets a test report these outcomes as ordinary
failures and carry on.

Do not rely on this for stack exhaustion: on Windows, SBCL can lock up
or die when the stack is exhausted, especially the second time."
  (handler-case (sb-ext:with-timeout *hang-timeout* (funcall thunk))
    (sb-ext:timeout () :hang)
    (storage-condition () :storage-exhausted)
    (error (condition) condition)))

(defmacro guarded (&body body)
  "Evaluate BODY under CALL-WITH-HANG-GUARD."
  `(call-with-hang-guard (lambda () ,@body)))

(defgeneric to-double (number)
  (:documentation "Convert NUMBER, a real or an LFT-STREAM, to a double-float.")
  (:method ((number real)) (coerce number 'double-float))
  (:method ((number lft:lft-stream)) (lft::lft-stream->double number)))

(defmacro guarded-double (form)
  "Evaluate FORM and convert its value to a double, under the hang guard."
  `(guarded (to-double ,form)))

(defun close-to? (expected actual)
  "True if ACTUAL is a real within 1d-9 of EXPECTED.  False, rather than
an error, if ACTUAL is one of the failure markers returned by GUARDED."
  (and (realp actual)
       (cl:< (cl:abs (cl:- expected actual)) 1d-9)))

(defun of-type? (type object)
  "TYPEP with the expected TYPE first, the order in which IS reports failures."
  (typep object type))

(defun exact-stream (rational)
  "Return the finite LFT-STREAM that represents RATIONAL exactly."
  (lft::->lft-stream rational))

(defun stream-less-than? (lft-stream rational)
  "Direct-style LFT-STREAM-LESS-THAN-RAT."
  (lft::lft-stream-less-than-rat lft-stream rational (constantly t) (constantly nil)))

(defun stream-greater-than? (lft-stream rational)
  "Direct-style LFT-STREAM-GREATER-THAN-RAT."
  (lft::lft-stream-greater-than-rat lft-stream rational (constantly t) (constantly nil)))
