c-----------------------------------------------------------------------
c\BeginDoc
c
c\Name: dahhgv
c
c\Description:
c  Reduces an M by M bordered matrix D pointing
c  southeast to upper Hessenberg form using Givens rotations
c  in a one-way chasing scheme in the style of Zha
c  (see reference 2 below).
c
c  Unlike dahtgv (the symmetric routine), whose input must be
c  pre-rotated, no such rotation of D is needed here.
c
c\Usage:
c  call dahhgv
c     ( M, D, LDD, Q, LDQ )
c
c\Arguments
c  M       Integer.  (INPUT)
c          Order of the bordered matrix D.  If M <= 2, D is already
c          upper Hessenberg and only Q is set (to the identity).
c
c  D       Double precision M by M array.  (INPUT/OUTPUT)
c          INPUT: D contains the bordered matrix
c              D = | S(1:k,1:k)      c*Q(m,1:k)' |,    k = M-1,
c                  | c*Q(m,1:k)         delta    |
c          where S is (real-Schur) quasi-upper-triangular.
c          OUTPUT: D contains Q'*D_old*Q. Its leading K by K block Hk
c          is upper Hessenberg, D(K+1,1:K) = beta*e_K^T for a scalar
c          beta, D(1:K,K+1) = Qk'*D_old(1:K,K+1), and D(K+1,K+1) =
c          delta (unchanged).
c
c  LDD     Integer.  (INPUT)
c          Leading dimension of D exactly as declared in the calling
c          program.
c
c  Q       Double precision M by M array.  (OUTPUT)
c          On output, Q contains the accumulated orthogonal
c          transformation such that D_new = Q' * D_old * Q. Q is
c          initialized to the identity internally.  Because no
c          rotation of D is needed, Q's leading K by K block is
c          exactly Qk (the transform used to obtain Hk = Qk'*S*Qk),
c          and Q's last row/column reduce to e_{K+1}.
c
c  LDQ     Integer.  (INPUT)
c          Leading dimension of Q exactly as declared in the calling
c          program.
c
c\EndDoc
c
c-----------------------------------------------------------------------
c
c\BeginLib
c
c\References:
c  1. Krylov-Schur and Implicit Restarting: A Bordered Hessenberg
c     Perspective, James Baglama, Kyle Monette, Vasilije Perovic,
c     (2026).
c  2. H. Zha, A two-way chasing scheme for reducing an arrowhead matrix
c     to tridiagonal form, J. Numer. Lin. Alg. Appl., 1 (1992), 49-57.
c  3. A Unified View of Arrowhead Matrix Transformations and Lanczos
c     Restarts, James Baglama, Kyle Monette, Vasilije Perovic, (2026).
c
c\Routines called:
c     dlaset  LAPACK matrix initialization routine.
c     dlartg  LAPACK Givens rotation construction routine.
c     drot    Level 1 BLAS that applies a plane rotation.
c
c\Author
c     James Baglama
c     Kyle Monette
c     Vasilije Perovic
c
c\EndLib
c
c-----------------------------------------------------------------------
c
      subroutine dahhgv
     &   ( m, d, ldd, q, ldq )
c
      integer    ldd, ldq, m
      Double precision
     &           d(ldd,m), q(ldq,m)
c
      Double precision
     &           zero, one
      parameter (zero = 0.0D+0, one = 1.0D+0)
c
      integer    c, cp1, r
      Double precision
     &           cs, sn, rr
c
      external   dlaset, dlartg, drot
c
c     %--------------------------------%
c     | Initialize Q to the identity.  |
c     %--------------------------------%
c
      call dlaset ('All', m, m, zero, one, q, ldq)
c
      do 100 r = m, 3, -1
c
c        %-------------------------------------------------------------%
c        | Chase the spike out of row r, one column at a time,         |
c        | starting from the border column 1 and working right until   |
c        | the entry just before the Hessenberg subdiagonal (column    |
c        | r-1) is cleared.                                            |
c        %-------------------------------------------------------------%
c
         do 90 c = 1, r-2
c
            if (d(r,c) .eq. zero) go to 90
c
            cp1 = c + 1
c
c           %-------------------------------------------------------%
c           | Construct the rotation (cs,sn) that zeros D(r,c)      |
c           | against D(r,c+1); this is a right rotation applied to |
c           | columns c:c+1, cf. dlartg(a,b,cs,sn,rr):              |
c           |    cs*a + sn*b = rr,   -sn*a + cs*b = 0               |
c           %-------------------------------------------------------%
c
            call dlartg (d(r,c), d(r,cp1), cs, sn, rr)
c
c           %--------------------------------------------------------%
c           | Column update (rows 1:r only): D(1:r,c:c+1) <- D * G'  |
c           | where G = [[sn,-cs],[cs,sn]] is the rotation embedded  |
c           | in columns/rows c,c+1.  This drives D(r,c) to zero and |
c           | D(r,c+1) to rr.                                        |
c           %--------------------------------------------------------%
c
            call drot (r, d(1,c), 1, d(1,cp1), 1, sn, -cs)
c
c           %--------------------------------------------------------%
c           | Row update (full column range 1:m): D(c:c+1,1:m) <- G  |
c           | * D(c:c+1,1:m).  The full range is required since the  |
c           | border row/column may still have the spike             |
c           %--------------------------------------------------------%
c
            call drot (m, d(c,1), ldd, d(cp1,1), ldd, sn, -cs)
c
c           %--------------------------------------------------------%
c           | Accumulate: Q(:,c:c+1) <- Q(:,c:c+1) * G'. After the   |
c           | sweeps m,...,r+1, columns c and c+1 of Q are zero      |
c           | below row min(m-1, c+1+m-r).                           |
c           %--------------------------------------------------------%
c
            call drot (min(m-1, cp1+m-r), q(1,c), 1, q(1,cp1), 1,
     &                 sn, -cs)
c
   90    continue
  100 continue
c
      return
c
c     %-----------------%
c     | End of dahhgv   |
c     %-----------------%
c
      end
