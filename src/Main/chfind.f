      SUBROUTINE CHFIND
*
*
*       Identification of global chain index.
*       -------------------------------------
*
      INCLUDE 'common6.h'
      COMMON/CHAINC/  XC(3,NCMAX),UC(3,NCMAX),BODYC(NCMAX),ICH,
     &                LISTC(LMAX)
*
*
*       Re-determine global chain index & perturber list after switching.
*       The reference body can be the c.m. of a dormant pair (REDUCE), and
*       c.m. bodies move when a pair is removed or a single escapes.
      DO 10 I = IFIRST,NTOT
          IF (NAME(I).EQ.0) THEN
              ICH = I
*       Update the chain perturber list consistently with new sequence.
              CALL CHLIST(ICH)
*       Resolve global coordinates & velocities of subsystem.
              CALL XCPRED(0)
              GO TO 20
          END IF
   10 CONTINUE
*
   20 RETURN
*
      END
