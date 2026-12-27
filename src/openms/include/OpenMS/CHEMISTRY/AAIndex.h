// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/config.h>

namespace OpenMS
{
  class AASequence;

  /**
    @brief Representation of selected %AAIndex properties

    The literature that describe the indices can be found with:
    @n Kawashima, S., Ogata, H., and Kanehisa, M. (1999).
    @n <em>AAindex: Amino Acid Index Database</em>,
    @n Nucleic Acids Res, 27(1), 368&ndash;369.

    The provided values are:
      - GB500      Estimated gas-phase basicity at 500 K,
      - VASM830103 Relative population of conformational state E,
      - NADH010106 Hydropathy scale (36% accessibility),
      - FAUJ880111 Positive charge,
      - WILM950102 Hydrophobicity coefficient in RP-HPLC, C8 with 0.1%TFA/MeCN/H2 O,
      - OOBM850104 Optimized average non-bonded energy per atom,
      - KHAG800101 The Kerr-constant increments,
      - NADH010107 Hydropathy scale (50% accessibility),
      - ROBB760107 Information measure for extended without H-bond,
      - FINA770101 Helix-coil equilibrium constant,
      - ARGP820102 Signal sequence helical potential.

    Upper-case one-letter-code can be used to access the properties of a single amino acid.

    @ingroup Chemistry
  */
  class OPENMS_DLLAPI AAIndex
  {

public:
    /// Constructor not implemented
    AAIndex() = delete;

    /// Returns if the residue is aliphatic (1.0 or 0.0)
    static double aliphatic(char aa);

    /// Returns if the residue is acidic (1.0 or 0.0)
    static double acidic(char aa);

    /// Returns if the residue is basic (1.0 or 0.0)
    static double basic(char aa);

    /// Returns if the residue is polar (1.0 or 0.0)
    static double polar(char aa);

    /**
      @brief The Kerr-constant increments (Khanarian-Moore, 1980)

      LIT:0611050b<br>
      Khanarian, G. and Moore, W.J.<br>
      The Kerr effect of amino acids in water<br>
      Aust. J. Chem. 33, 1727-1741 (1980) (Cys Lys Tyr !)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getKHAG800101(char aa);

    /**
      @brief Relative population of conformational state E (Vasquez et al., 1983)

      LIT:0908110<br>
      Vasquez, M., Nemethy, G. and Scheraga, H.A.<br>
      Computed conformational states of the 20 naturally occurring amino acid
      residues and of the prototype residue alpha-aminobutyric acid<br>
      Macromolecules 16, 1043-1049 (1983) (Pro !)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getVASM830103(char aa);

    /**
      @brief Hydropathy scale based on self-information values in the two-state model (36% accessibility) (Naderi-Manesh et al., 2001)

      PMID:11170200<br>
      Naderi-Manesh, H., Sadeghi, M., Arab, S. and Moosavi Movahedi, A.A.<br>
      Prediction of protein surface accessibility with information theory<br>
      Proteins. 42, 452-459 (2001)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getNADH010106(char aa);

    /**
      @brief Hydropathy scale based on self-information values in the two-state model (50% accessibility) (Naderi-Manesh et al., 2001)

      PMID:11170200<br>
      Naderi-Manesh, H., Sadeghi, M., Arab, S. and Moosavi Movahedi, A.A.<br>
      Prediction of protein surface accessibility with information theory<br>
      Proteins. 42, 452-459 (2001)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getNADH010107(char aa);

    /**
      @brief Hydrophobicity coefficient in RP-HPLC, C8 with 0.1%TFA/MeCN/H2O (Wilce et al. 1995)

      Wilce, M.C., Aguilar, M.I. and Hearn, M.T.<br>
      Physicochemical basis of amino acid hydrophobicity scales: evaluation of four
      new scales of amino acid hydrophobicity coefficients derived from RP-HPLC of
      peptides<br>
      Anal Chem. 67, 1210-1219 (1995)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getWILM950102(char aa);

    /**
      @brief Information measure for extended without H-bond (Robson-Suzuki, 1976)

      PMID:1003471<br>
      Robson, B. and Suzuki, E.<br>
      Conformational properties of amino acid residues in globular proteins<br>
      J. Mol. Biol. 107, 327-356 (1976)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getROBB760107(char aa);

    /**
      @brief Optimized average non-bonded energy per atom (Oobatake et al., 1985)

      LIT:1207075b<br>
      Oobatake, M., Kubota, Y. and Ooi, T.<br>
      Optimization of amino acid parameters for correspondence of sequence to
      tertiary structures of proteins<br>
      Bull. Inst. Chem. Res., Kyoto Univ. 63, 82-94 (1985)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getOOBM850104(char aa);

    /**
      @brief Positive charge (Fauchere et al., 1988)

      LIT:1414114 PMID:3209351<br>
      Fauchere, J.L., Charton, M., Kier, L.B., Verloop, A. and Pliska, V.<br>
      Amino acid side chain parameters for correlation studies in biology and
      pharmacology<br>
      Int. J. Peptide Protein Res. 32, 269-278 (1988)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getFAUJ880111(char aa);

    /**
      @brief Helix-coil equilibrium constant (Finkelstein-Ptitsyn, 1977)

      LIT:2004052b PMID:843599<br>
      Finkelstein, A.V. and Ptitsyn, O.B.<br>
      Theory of protein molecule self-organization. II. A comparison of calculated
      thermodynamic parameters of local secondary structures with experiments<br>
      Biopolymers 16, 497-524 (1977) (Pro 0.096)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getFINA770101(char aa);

    /**
      @brief Signal sequence helical potential (Argos et al., 1982)

      LIT:0901079b PMID:7151796<br>
      Argos, P., Rao, J.K.M. and Hargrave, P.A.<br>
      Structural prediction of membrane-bound proteins<br>
      Eur. J. Biochem. 128, 565-575 (1982)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double getARGP820102(char aa);

    /**
      @brief Calculates an estimated gas-phase basicity for an amino acid sequence at a given temperature

      Energy level E at each protonation site i is -GB(i) fractional proton population of a microstate k is <br>
      P_k = exp (- E_k/(RT)) / ( sum_i exp (- E_i/(RT))) <br>
      The apparent proton association constant K_app: K_app = sum_i GB(i)/(RT)<br>
      Then the apparent GB is GB_app^ion = R * T * ln(K_app)

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double calculateGB(const AASequence& seq, double T = 500.0);

protected:

    /**
      @brief Calculates part of the gas-phase basicity

      For a detailed description see @ref calculateGB(const AASequence&, double) .

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double GBsidechain_(char aa);

    /**
      @brief Calculates part of the gas-phase basicity

      For a detailed description see @ref calculateGB(const AASequence&, double) .

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double GBleft_(char aa);

    /**
      @brief Calculates part of the gas-phase basicity

      For a detailed description see @ref calculateGB(const AASequence&, double) .

      @exception InvalidValue is thrown if an undefined one-letter-code is used
    */
    static double GBdeltaright_(char aa);
  };

}
