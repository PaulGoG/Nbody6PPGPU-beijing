      SUBROUTINE TPERT(IPAIR,GA,DT)
*
*
*       Perturbation time scale.
*       ------------------------
*
      INCLUDE 'common6.h'
      COMMON/CHAINC/  XC(3,NCMAX),UC(3,NCMAX),BODYC(NCMAX),ICH,
     &                LISTC(LMAX)
*
*
*       Set c.m. index and initialize scalars.
      I = N + IPAIR
      FMAX = 0.0
C      DTIN = 1.0E+20
C      JCL = 0
C      NNB1 = LIST(1,I) + 1
*
*       Check rare case of no neighbours.
      IF (LIST(1,I).EQ.0) THEN
C      IF (NNB1.LE.1) THEN
          DT = 2.0*STEPR(I)
          GO TO 40
      END IF
*
C*       Find the most likely perturbers (first approach & maximum force).
C      DO 10 L = 2,NNB1
C          J = LIST(L,I)
C          call jpred(J,TIME,TIME)
C          RIJ2 = 0.0
C          RDOT = 0.0
C*
C          DO 6 K = 1,3
C              XREL = X(K,J) - X(K,I)
C              VREL = XDOT(K,J) - XDOT(K,I)
C              RIJ2 = RIJ2 + XREL**2
C              RDOT = RDOT + XREL*VREL
C    6     CONTINUE
C*
C          VR = RDOT/RIJ2
C          IF (VR.LT.DTIN) THEN
C              DTIN = VR
C*       Note DTIN is inverse travel time to include case of no RDOT < 0.
C              RCRIT2 = RIJ2
C              JCRIT = J
C          END IF
C          FIJ = (BODY(I) + BODY(J))/RIJ2
C          IF (FIJ.GT.FMAX) THEN
C              FMAX = FIJ
C              RJMIN2 = RIJ2
C              JCL = J
C          END IF
C   10 CONTINUE
*
      JCRIT = IMINR(I)
*       IMINR dates from the last irregular step of the c.m. and is not
*       renamed when KS formation or termination moves bodies: it can be
*       an address above NTOT (JPRED then resolved the first two single
*       bodies as the components of a pair that is gone), the c.m. itself
*       or a ghost. Such a value gives the step of the c.m., as none does.
      IF (JCRIT.GT.NTOT.OR.JCRIT.EQ.I) JCRIT = 0
      IF (JCRIT.GT.0) THEN
         IF (BODY(JCRIT).LE.0.0D0) JCRIT = 0
      END IF
      IF(JCRIT.LE.0) THEN
         DT = STEP(I)
         GO TO 20
      END IF
      CALL JPRED(JCRIT,TIME,TIME)
*       The two sums start from zero (their initialization stood among
*       the lines commented out above; they held what the stack held).
      RIJ2 = 0.0D0
      RDOT = 0.0D0
      DO K = 1,3
         XREL = X(K,JCRIT) - X(K,I)
         VREL = XDOT(K,JCRIT) - XDOT(K,I)
         RIJ2 = RIJ2 + XREL**2
         RDOT = RDOT + XREL*VREL
      END DO
      DTIN = RDOT/RIJ2
      RCRIT2 = RIJ2
*
*       Form radial velocity of body with shortest approach time (if any).
      RCRIT = SQRT(RCRIT2)
      RDOT = RCRIT*ABS(DTIN)
      A1 = 2.0/(BODY(I)*GA)
      SEMI = -0.5*BODY(I)/H(IPAIR)
*
*       Use the actual apocentre for unperturbed travel time.
      ECC2 = (1.0 - R(IPAIR)/SEMI)**2 + TDOT2(IPAIR)**2/(BODY(I)*SEMI)
      RI = SEMI*(1.0 + SQRT(ECC2))
*
*       Estimate time interval to reach tidal perturbation of GA.
      DT = (RCRIT - RI*(BODY(JCRIT)*A1)**0.3333)/RDOT
*
*       Compare the travel time based on acceleration only.
      DTMAX = SQRT(2.0D0*ABS(DT)*RDOT*RCRIT2/(BODY(I) + BODY(JCRIT)))
      DT = MIN(DT,DTMAX)
*
*       Skip dominant force test if there is only one critical body.
C      IF (JCRIT.NE.JCL) THEN
C*       Form the return time of the dominant body and choose the minimum.
C          DR = SQRT(RJMIN2) - RI*(BODY(JCL)*A1)**0.3333
C          DTMAX = SQRT(2.0D0*ABS(DR)/FMAX)
C          DT = MIN(DT,DTMAX)
C      END IF
*
*       Apply safety test in case background force dominates c.m. motion.
      DT = MIN(DT,4.0D0*STEP(I))
      DT = MAX(DT,0.0D0)
*
*       Include the members of a chain, which can come to the pair while
*       the c.m. #ICH stays away (exchanges: the largest speed is taken).
   20 IF (NCH.GT.0) THEN
          SEMI = -0.5*BODY(I)/H(IPAIR)
          ECC2 = (1.0 - R(IPAIR)/SEMI)**2 + TDOT2(IPAIR)**2/
     &                                                 (BODY(I)*SEMI)
          RI = SEMI*(1.0 + SQRT(ECC2))*(2.0*BODY(ICH)/
     &                                        (BODY(I)*GA))**0.3333
          R2 = 1.0D+20
          V2 = 0.0D0
          DO 30 L = 1,NCH
              R2 = MIN(R2,(XC(1,L) - X(1,I))**2 +
     &                    (XC(2,L) - X(2,I))**2 +
     &                    (XC(3,L) - X(3,I))**2)
              V2 = MAX(V2,(UC(1,L) - XDOT(1,I))**2 +
     &                    (UC(2,L) - XDOT(2,I))**2 +
     &                    (UC(3,L) - XDOT(3,I))**2)
   30     CONTINUE
          DT = MIN(DT,(SQRT(R2) - RI)/SQRT(V2))
          DT = MAX(DT,0.0D0)
      END IF
*
   40 RETURN
*
      END
