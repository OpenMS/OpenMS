// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Hendrik Weisser, Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/DATASTRUCTURES/DataValue.h>
#include <OpenMS/test_config.h>

///////////////////////////
#include <OpenMS/KERNEL/BaseFeature.h>
///////////////////////////

#include <OpenMS/METADATA/PeptideIdentification.h>

START_TEST(BaseFeature, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;
using namespace std;

typedef BaseFeature::QualityType QualityType;
typedef BaseFeature::WidthType WidthType;
BaseFeature* feat_ptr = nullptr;
BaseFeature* feat_nullPointer = nullptr;

START_SECTION((BaseFeature()))
{
  feat_ptr = new BaseFeature;
  TEST_NOT_EQUAL(feat_ptr, feat_nullPointer);
}
END_SECTION

START_SECTION((~BaseFeature()))
{
  delete feat_ptr;
}
END_SECTION

START_SECTION((QualityType getQuality() const))
  BaseFeature p;
  TEST_REAL_SIMILAR(p.getQuality(), 0.0)
  // continued in "setQuality" test
END_SECTION

START_SECTION((void setQuality(QualityType q)))
  BaseFeature p;
  p.setQuality((QualityType) 123.456);
  TEST_REAL_SIMILAR(p.getQuality(), 123.456)
  p.setQuality((QualityType)-0.12345);
  TEST_REAL_SIMILAR(p.getQuality(), -0.12345)
  p.setQuality((QualityType)0.0);
  TEST_REAL_SIMILAR(p.getQuality(), 0.0)
END_SECTION

START_SECTION((WidthType getWidth() const))
  BaseFeature p;
  TEST_REAL_SIMILAR(p.getWidth(), 0.0)
  // continued in "setWidth" test
END_SECTION

START_SECTION((void setWidth(WidthType fwhm)))
  BaseFeature p;
  p.setWidth((WidthType) 123.456);
  TEST_REAL_SIMILAR(p.getWidth(), (WidthType) 123.456)
  p.setWidth((WidthType) -0.12345);
  TEST_REAL_SIMILAR(p.getWidth(), (WidthType) -0.12345)
  p.setWidth((WidthType) 0.0);
  TEST_REAL_SIMILAR(p.getWidth(), (WidthType) 0.0)
END_SECTION

START_SECTION([EXTRA](IntensityType getIntensity() const))
  const BaseFeature p;
  TEST_REAL_SIMILAR(p.getIntensity(), 0.0)
END_SECTION

START_SECTION([EXTRA](const PositionType& getPosition() const))
  const BaseFeature	p;
  TEST_REAL_SIMILAR(p.getPosition()[0], 0.0)
  TEST_REAL_SIMILAR(p.getPosition()[1], 0.0)
END_SECTION

START_SECTION([EXTRA](IntensityType& getIntensity()))
  BaseFeature p;
  TEST_REAL_SIMILAR(p.getIntensity(), 0.0f)
  p.setIntensity(123.456f);
  TEST_REAL_SIMILAR(p.getIntensity(), 123.456f)
  p.setIntensity(-0.12345f);
  TEST_REAL_SIMILAR(p.getIntensity(), -0.12345f)
  p.setIntensity(0.0f);
  TEST_REAL_SIMILAR(p.getIntensity(), 0.0f)
END_SECTION

START_SECTION([EXTRA](PositionType& getPosition()))
  BaseFeature::PositionType pos;
  BaseFeature p;
  pos = p.getPosition();
  TEST_REAL_SIMILAR(pos[0], 0.0)
  TEST_REAL_SIMILAR(pos[1], 0.0)
  pos[0] = 1.0;
  pos[1] = 2.0;
  p.setPosition(pos);
  BaseFeature::PositionType pos2(p.getPosition());
  TEST_REAL_SIMILAR(pos2[0], 1.0)
  TEST_REAL_SIMILAR(pos2[1], 2.0)
END_SECTION

START_SECTION((const ChargeType& getCharge() const))
{
  BaseFeature const tmp;
  TEST_EQUAL(tmp.getCharge(),0);
  // continued in "setCharge" test
}
END_SECTION

START_SECTION((void setCharge(const ChargeType &ch)))
{
  BaseFeature tmp;
  TEST_EQUAL(tmp.getCharge(),0);
  tmp.setCharge(17);
  TEST_EQUAL(tmp.getCharge(),17);
}
END_SECTION

START_SECTION((BaseFeature(const BaseFeature &feature)))
{
  BaseFeature::PositionType pos;
  pos[0] = 21.21;
  pos[1] = 22.22;
  BaseFeature p;
  p.setIntensity(123.456f);
  p.setPosition(pos);
  p.setMetaValue("cluster_id", 4711);
  p.setQuality((QualityType)0.9);

  BaseFeature copy_of_p(p);
  BaseFeature::PositionType pos2 = copy_of_p.getPosition();
  BaseFeature::IntensityType i2 = copy_of_p.getIntensity();
  BaseFeature::QualityType q2 = copy_of_p.getQuality();

  TEST_REAL_SIMILAR(i2, 123.456)
  TEST_REAL_SIMILAR(pos2[0], 21.21)
  TEST_REAL_SIMILAR(pos2[1], 22.22)
  TEST_EQUAL(copy_of_p.getMetaValue("cluster_id"), DataValue(4711));
  TEST_REAL_SIMILAR(q2, 0.9)
}
END_SECTION

START_SECTION((BaseFeature(BaseFeature &&feature)))
{
  // Ensure that BaseFeature has a no-except move constructor (otherwise
  // std::vector is inefficient and will copy instead of move).
  TEST_EQUAL(noexcept(BaseFeature(std::declval<BaseFeature&&>())), true)

  BaseFeature::PositionType pos;
  pos[0] = 21.21;
  pos[1] = 22.22;
  BaseFeature p;
  p.setIntensity(123.456f);
  p.setPosition(pos);
  p.setMetaValue("cluster_id",4711);
  p.setQuality((QualityType)0.9);

  BaseFeature orig = p;
  BaseFeature copy_of_p(std::move(p));

  BaseFeature::PositionType pos2 = copy_of_p.getPosition();
  BaseFeature::IntensityType i2 = copy_of_p.getIntensity();
  BaseFeature::QualityType q2 = copy_of_p.getQuality();

  TEST_REAL_SIMILAR(i2, 123.456)
  TEST_REAL_SIMILAR(pos2[0], 21.21)
  TEST_REAL_SIMILAR(pos2[1], 22.22)
  TEST_EQUAL(copy_of_p.getMetaValue("cluster_id"), DataValue(4711));
  TEST_REAL_SIMILAR(q2, 0.9)
}
END_SECTION

START_SECTION((BaseFeature(const Peak2D& point)))
{
  Peak2D point;
  point.setRT(1.23);
  point.setMZ(4.56);
  point.setIntensity(OpenMS::Peak2D::IntensityType(7.89));

  BaseFeature copy(point);
  TEST_REAL_SIMILAR(copy.getRT(), 1.23);
  TEST_REAL_SIMILAR(copy.getMZ(), 4.56);
  TEST_REAL_SIMILAR(copy.getIntensity(), 7.89);
  TEST_EQUAL(copy.getQuality(), 0.0);
  TEST_EQUAL(copy.getCharge(), 0);
  TEST_EQUAL(copy.getWidth(), 0.0);
  TEST_EQUAL(copy.getPeptideIdentifications().empty(), true);
}
END_SECTION

START_SECTION((BaseFeature(const RichPeak2D& point)))
{
  RichPeak2D point;
  point.setRT(1.23);
  point.setMZ(4.56);
  point.setIntensity(OpenMS::Peak2D::IntensityType(7.89));
  point.setMetaValue("meta", "test");

  BaseFeature copy(point);
  TEST_REAL_SIMILAR(copy.getRT(), 1.23);
  TEST_REAL_SIMILAR(copy.getMZ(), 4.56);
  TEST_REAL_SIMILAR(copy.getIntensity(), 7.89);
  TEST_EQUAL(copy.getMetaValue("meta"), "test");
  TEST_EQUAL(copy.getQuality(), 0.0);
  TEST_EQUAL(copy.getCharge(), 0);
  TEST_EQUAL(copy.getWidth(), 0.0);
  TEST_EQUAL(copy.getPeptideIdentifications().empty(), true);
}
END_SECTION

START_SECTION((BaseFeature& operator=(const BaseFeature& rhs)))
  BaseFeature::PositionType pos;
  pos[0] = 21.21;
  pos[1] = 22.22;
  BaseFeature p;
  p.setIntensity(123.456f);
  p.setPosition(pos);
  p.setQuality((QualityType)0.9);

  BaseFeature copy_of_p;
  copy_of_p = p;

  BaseFeature::PositionType pos2 = copy_of_p.getPosition();
  BaseFeature::IntensityType i2 = copy_of_p.getIntensity();
  BaseFeature::QualityType q2 =  copy_of_p.getQuality();

  TEST_REAL_SIMILAR(i2, 123.456)
  TEST_REAL_SIMILAR(pos2[0], 21.21)
  TEST_REAL_SIMILAR(pos2[1], 22.22)
  TEST_REAL_SIMILAR(q2, 0.9)
END_SECTION

START_SECTION((bool operator==(const BaseFeature &rhs) const))
{
  BaseFeature p1;
  BaseFeature p2(p1);
  TEST_TRUE(p1 == p2)

  p1.setIntensity(5.0f);
  p1.setQuality((QualityType)0.9);
  TEST_EQUAL(p1 == p2, false)
  p2.setIntensity(5.0f);
  p2.setQuality((QualityType)0.9);
  TEST_TRUE(p1 == p2)

  p1.getPosition()[0] = 5;
  TEST_EQUAL(p1 == p2, false)
  p2.getPosition()[0] = 5;
  TEST_TRUE(p1 == p2)

  PeptideIdentificationList peptides(1);
  p1.setPeptideIdentifications(peptides);
  TEST_EQUAL(p1 == p2, false);
  p2.setPeptideIdentifications(peptides);
  TEST_TRUE(p1 == p2);
}
END_SECTION

START_SECTION((bool operator!=(const BaseFeature& rhs) const))
  BaseFeature p1;
  BaseFeature p2(p1);
  TEST_EQUAL(p1 != p2, false)

  p1.setIntensity(5.0f);
  TEST_FALSE(p1 == p2)
  p2.setIntensity(5.0f);
  TEST_EQUAL(p1 != p2, false)

  p1.getPosition()[0] = 5;
  TEST_FALSE(p1 == p2)
  p2.getPosition()[0] = 5;
  TEST_EQUAL(p1 != p2, false)

  PeptideIdentificationList peptides(1);
  p1.setPeptideIdentifications(peptides);
  TEST_FALSE(p1 == p2);
  p2.setPeptideIdentifications(peptides);
  TEST_EQUAL(p1 != p2, false);
END_SECTION

START_SECTION(([EXTRA]meta info with copy constructor))
  BaseFeature p;
  p.setMetaValue(2,std::string("bla"));
  BaseFeature p2(p);
  TEST_EQUAL(p.getMetaValue(2), "bla")
  TEST_EQUAL(p2.getMetaValue(2), "bla")
  p.setMetaValue(2,std::string("bluff"));
  TEST_EQUAL(p.getMetaValue(2), "bluff")
  TEST_EQUAL(p2.getMetaValue(2), "bla")
END_SECTION

START_SECTION(([EXTRA]meta info with assignment))
  BaseFeature p;
  p.setMetaValue(2,std::string("bla"));
  BaseFeature p2 = p;
  TEST_EQUAL(p.getMetaValue(2), "bla")
  TEST_EQUAL(p2.getMetaValue(2), "bla")
  p.setMetaValue(2,std::string("bluff"));
  TEST_EQUAL(p.getMetaValue(2), "bluff")
  TEST_EQUAL(p2.getMetaValue(2), "bla")
END_SECTION

START_SECTION(([BaseFeature::QualityLess] bool operator()(const BaseFeature &left, const BaseFeature &right) const ))
  BaseFeature f1, f2;
  f1.setQuality((QualityType)0.94);
  f2.setQuality((QualityType)0.78);
  BaseFeature::QualityLess oql;

  TEST_EQUAL(oql(f1, f2), 0);
  TEST_EQUAL(oql(f2, f1), 1);
END_SECTION

START_SECTION(([BaseFeature::QualityLess] bool operator()(const BaseFeature &left, const QualityType &right) const ))
  BaseFeature f1, f2;
  f1.setQuality((QualityType)0.94);
  f2.setQuality((QualityType)0.78);
  BaseFeature::QualityType rhs = f1.getQuality();
  BaseFeature::QualityLess oql;

  TEST_EQUAL(oql(f1, rhs), 0);
  TEST_EQUAL(oql(f2, rhs), 1);
END_SECTION

START_SECTION(([BaseFeature::QualityLess] bool operator()(const QualityType& left, const BaseFeature& right) const))
  BaseFeature f1, f2;
  f1.setQuality((QualityType)0.94);
  f2.setQuality((QualityType)0.78);
  BaseFeature::QualityType lhs = f2.getQuality();
  BaseFeature::QualityLess oql;

  TEST_EQUAL(oql(lhs,f2), 0);
  TEST_EQUAL(oql(lhs,f1), 1);
END_SECTION

START_SECTION(([BaseFeature::QualityLess] bool operator()(const QualityType& left, const QualityType& right) const ))
  BaseFeature f1, f2;
  f1.setQuality((QualityType)0.94);
  f2.setQuality((QualityType)0.78);
  BaseFeature::QualityType lhs = f1.getQuality();
  BaseFeature::QualityType rhs = f2.getQuality();
  BaseFeature::QualityLess oql;

  TEST_EQUAL(oql(lhs,rhs), 0);
  TEST_EQUAL(oql(rhs,lhs), 1);
END_SECTION


START_SECTION((const PeptideIdentificationList& getPeptideIdentifications() const))
  BaseFeature tmp;
  PeptideIdentificationList vec(tmp.getPeptideIdentifications());
  TEST_EQUAL(vec.size(), 0);
END_SECTION

START_SECTION((void setPeptideIdentifications(const PeptideIdentificationList& peptides)))
  BaseFeature tmp;
  PeptideIdentificationList vec;

  tmp.setPeptideIdentifications(vec);
  TEST_EQUAL(tmp.getPeptideIdentifications().size(), 0);

  PeptideIdentification dbs;
  vec.push_back(dbs);
  tmp.setPeptideIdentifications(vec);
  TEST_EQUAL(tmp.getPeptideIdentifications().size(), 1);
END_SECTION

START_SECTION((PeptideIdentificationList& getPeptideIdentifications()))
  BaseFeature tmp;

  tmp.getPeptideIdentifications().resize(1);
  TEST_EQUAL(tmp.getPeptideIdentifications().size(), 1);
END_SECTION

START_SECTION((AnnotationState getAnnotationState() const))
  BaseFeature tmp;
  PeptideIdentificationList vec;
  PeptideIdentificationList& ids = tmp.getPeptideIdentifications();

  TEST_EQUAL(tmp.getAnnotationState(), BaseFeature::AnnotationState::FEATURE_ID_NONE);
  ids.resize(1);
  TEST_EQUAL(tmp.getAnnotationState(), BaseFeature::AnnotationState::FEATURE_ID_NONE);

  PeptideHit hit;
  hit.setSequence(AASequence::fromString("ABCDE"));
  ids[0].setHits(std::vector<PeptideHit>(1, hit));
  TEST_EQUAL(tmp.getAnnotationState(), BaseFeature::AnnotationState::FEATURE_ID_SINGLE);

  ids.resize(2);
  ids[1].setHits(std::vector<PeptideHit>(1, hit)); // same as first hit
  //tmp.setPeptideIdentifications(ids);
  TEST_EQUAL(tmp.getAnnotationState(), BaseFeature::AnnotationState::FEATURE_ID_MULTIPLE_SAME);

  hit.setSequence(AASequence::fromString("KRGH"));
  ids[1].setHits(std::vector<PeptideHit>(1, hit)); // different to first hit
  TEST_EQUAL(tmp.getAnnotationState(), BaseFeature::AnnotationState::FEATURE_ID_MULTIPLE_DIVERGENT);
END_SECTION

START_SECTION((AnnotationState getAnnotationState(const IdentificationData& data) const))
{
  IdentificationData data;
  auto& run = data.addRun("search", IdentificationData::MoleculeKind::COMPOUND);
  const auto query = run.addIdentification(run.addSource({}), {});
  IdentificationData::MatchData match;
  match.encoding = IdentificationData::Encoding::DATABASE_ID;
  BaseFeature feature;
  TEST_TRUE(feature.getAnnotationState(data) == BaseFeature::AnnotationState::FEATURE_ID_NONE)
  match.representation = "HMDB:1";
  feature.addIDMatch({run.getUuid(), run.addMatch(query, match)});
  TEST_TRUE(feature.getAnnotationState() == BaseFeature::AnnotationState::FEATURE_ID_SINGLE)
  TEST_TRUE(feature.getAnnotationState(data) == BaseFeature::AnnotationState::FEATURE_ID_SINGLE)
  match.charge = 2;
  feature.addIDMatch({run.getUuid(), run.addMatch(query, match)});
  TEST_TRUE(feature.getAnnotationState(data) == BaseFeature::AnnotationState::FEATURE_ID_MULTIPLE_SAME)
  match.representation = "HMDB:2";
  feature.addIDMatch({run.getUuid(), run.addMatch(query, match)});
  TEST_TRUE(feature.getAnnotationState(data) == BaseFeature::AnnotationState::FEATURE_ID_MULTIPLE_DIVERGENT)
  TEST_EXCEPTION(Exception::MissingInformation, feature.getAnnotationState()) // several matches need their data
  TEST_EXCEPTION(Exception::MissingInformation, feature.getAnnotationState(IdentificationData()))
}
END_SECTION

START_SECTION((sortPeptideIdentifications()))
    BaseFeature tmp;
    PeptideIdentificationList vec;
    PeptideIdentificationList& ids = tmp.getPeptideIdentifications();

    ids.resize(3);

    PeptideHit hit;
    hit.setSequence(AASequence::fromString("ABCDE"));
    hit.setScore(0.8);
    ids[0].setHits(std::vector<PeptideHit>(1, hit));

    hit.setScore(0.5);
    ids[1].getHits().push_back(hit); // same as first hi

    hit.setSequence(AASequence::fromString("KRGH"));
    hit.setScore(0.9);
    ids[1].getHits().push_back(hit); // different to first hit

    //ids[2] is empty.

    tmp.sortPeptideIdentifications();
    TEST_EQUAL(ids[0].getHits()[0].getScore(), 0.9);
    TEST_EQUAL(ids[2].empty(), true);
END_SECTION

START_SECTION([EXTRA] sortPeptideIdentifications() with a hit-less identification that is not empty())
{
  // An identification read from featureXML carries an identifier and a score type even when it
  // has no hits, so PeptideIdentification::empty() is false for it. Sorting must not read the
  // (non-existent) first hit of such an identification.
  BaseFeature tmp;
  PeptideIdentificationList& ids = tmp.getPeptideIdentifications();
  ids.resize(3);

  // ids[0]: identifier and score type, but no hits
  ids[0].setIdentifier("run_1");
  ids[0].setScoreType("q-value");
  ids[0].setHigherScoreBetter(false);
  TEST_EQUAL(ids[0].empty(), false)
  TEST_EQUAL(ids[0].getHits().empty(), true)

  PeptideHit hit;
  hit.setSequence(AASequence::fromString("ABCDE"));
  hit.setScore(0.8);
  ids[1].setIdentifier("run_0");
  ids[1].setScoreType("score");
  ids[1].insertHit(hit);

  hit.setSequence(AASequence::fromString("KRGH"));
  hit.setScore(0.5);
  ids[2].setIdentifier("run_0");
  ids[2].setScoreType("score");
  ids[2].insertHit(hit);
  hit.setSequence(AASequence::fromString("PEPTIDE"));
  hit.setScore(0.9);
  ids[2].insertHit(hit); // best hit of ids[2], inserted last on purpose

  tmp.sortPeptideIdentifications();

  TEST_EQUAL(ids.size(), 3)
  // best top hit first
  TEST_EQUAL(ids[0].getHits().size(), 2)
  TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 0.9)
  TEST_STRING_EQUAL(ids[0].getHits()[0].getSequence().toString(), "PEPTIDE")
  TEST_REAL_SIMILAR(ids[0].getHits()[1].getScore(), 0.5)
  TEST_EQUAL(ids[1].getHits().size(), 1)
  TEST_REAL_SIMILAR(ids[1].getHits()[0].getScore(), 0.8)
  TEST_STRING_EQUAL(ids[1].getHits()[0].getSequence().toString(), "ABCDE")
  // the hit-less identification last, and unchanged
  TEST_EQUAL(ids[2].getHits().empty(), true)
  TEST_STRING_EQUAL(ids[2].getIdentifier(), "run_1")
  TEST_STRING_EQUAL(ids[2].getScoreType(), "q-value")
  TEST_EQUAL(ids[2].isHigherScoreBetter(), false)
  TEST_EQUAL(ids[2].empty(), false)

  // sorting a sorted feature changes nothing
  const PeptideIdentificationList sorted_once = ids;
  tmp.sortPeptideIdentifications();
  TEST_TRUE(ids == sorted_once)

  // Two hit-less identifications are equivalent: they keep their relative order behind the
  // identification with hits.
  BaseFeature tmp2;
  PeptideIdentificationList& ids2 = tmp2.getPeptideIdentifications();
  ids2.resize(3);
  ids2[0].setIdentifier("first_without_hits");
  ids2[1].setIdentifier("second_without_hits");
  hit.setScore(0.1);
  ids2[2].insertHit(hit);
  tmp2.sortPeptideIdentifications();
  TEST_EQUAL(ids2.size(), 3)
  TEST_EQUAL(ids2[0].getHits().size(), 1)
  TEST_STRING_EQUAL(ids2[1].getIdentifier(), "first_without_hits")
  TEST_STRING_EQUAL(ids2[2].getIdentifier(), "second_without_hits")

  // Only hit-less identifications: nothing to compare by score, order kept.
  BaseFeature tmp3;
  PeptideIdentificationList& ids3 = tmp3.getPeptideIdentifications();
  ids3.resize(2);
  ids3[0].setIdentifier("a");
  ids3[1].setIdentifier("b");
  tmp3.sortPeptideIdentifications();
  TEST_EQUAL(ids3.size(), 2)
  TEST_STRING_EQUAL(ids3[0].getIdentifier(), "a")
  TEST_STRING_EQUAL(ids3[1].getIdentifier(), "b")

  // No identifications at all.
  BaseFeature tmp4;
  tmp4.sortPeptideIdentifications();
  TEST_EQUAL(tmp4.getPeptideIdentifications().empty(), true)
}
END_SECTION

START_SECTION([EXTRA] sortPeptideIdentifications() sorts the hits of a single identification)
{
  // With a single identification the sort never compares anything, so sorting the hits inside
  // the comparator (as the code used to) left them untouched.
  BaseFeature tmp;
  PeptideIdentificationList& ids = tmp.getPeptideIdentifications();
  ids.resize(1);

  PeptideHit hit;
  hit.setSequence(AASequence::fromString("ABCDE"));
  hit.setScore(0.2);
  ids[0].insertHit(hit);
  hit.setSequence(AASequence::fromString("KRGH"));
  hit.setScore(0.7);
  ids[0].insertHit(hit);
  hit.setSequence(AASequence::fromString("PEPTIDE"));
  hit.setScore(0.5);
  ids[0].insertHit(hit);

  tmp.sortPeptideIdentifications();
  TEST_EQUAL(ids.size(), 1)
  TEST_EQUAL(ids[0].getHits().size(), 3)
  TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 0.7)
  TEST_STRING_EQUAL(ids[0].getHits()[0].getSequence().toString(), "KRGH")
  TEST_REAL_SIMILAR(ids[0].getHits()[1].getScore(), 0.5)
  TEST_REAL_SIMILAR(ids[0].getHits()[2].getScore(), 0.2)

  // the hits follow the score orientation of their identification
  ids[0].setHigherScoreBetter(false);
  tmp.sortPeptideIdentifications();
  TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 0.2)
  TEST_STRING_EQUAL(ids[0].getHits()[0].getSequence().toString(), "ABCDE")
  TEST_REAL_SIMILAR(ids[0].getHits()[1].getScore(), 0.5)
  TEST_REAL_SIMILAR(ids[0].getHits()[2].getScore(), 0.7)
}
END_SECTION

START_SECTION([EXTRA] sortPeptideIdentifications() with identifications of opposite score orientation)
{
  auto make_feature = [](std::initializer_list<PeptideIdentification> ids_in)
  {
    BaseFeature f;
    for (const PeptideIdentification& id : ids_in)
    {
      f.getPeptideIdentifications().push_back(id);
    }
    return f;
  };

  // A: higher is better, best hit 0.2; B: lower is better, best hit 0.5; C: higher is better,
  // best hit 0.4. The hits are inserted worst first on purpose.
  PeptideHit hit;
  hit.setSequence(AASequence::fromString("AAAK"));

  PeptideIdentification a, b, c;
  a.setIdentifier("A");
  a.setHigherScoreBetter(true);
  hit.setScore(0.1);
  a.insertHit(hit);
  hit.setScore(0.2);
  a.insertHit(hit);

  b.setIdentifier("B");
  b.setHigherScoreBetter(false);
  hit.setScore(0.9);
  b.insertHit(hit);
  hit.setScore(0.5);
  b.insertHit(hit);

  c.setIdentifier("C");
  c.setHigherScoreBetter(true);
  hit.setScore(0.4);
  c.insertHit(hit);

  // One orientation for all comparisons, taken from the first identification with hits (A:
  // higher is better): B (0.5) before C (0.4) before A (0.2).
  BaseFeature tmp = make_feature({a, b, c});
  tmp.sortPeptideIdentifications();
  const PeptideIdentificationList& ids = tmp.getPeptideIdentifications();
  TEST_EQUAL(ids.size(), 3)
  TEST_STRING_EQUAL(ids[0].getIdentifier(), "B")
  TEST_STRING_EQUAL(ids[1].getIdentifier(), "C")
  TEST_STRING_EQUAL(ids[2].getIdentifier(), "A")
  // the hits of every identification are sorted by its own orientation
  TEST_REAL_SIMILAR(ids[0].getHits()[0].getScore(), 0.5)
  TEST_REAL_SIMILAR(ids[0].getHits()[1].getScore(), 0.9)
  TEST_REAL_SIMILAR(ids[1].getHits()[0].getScore(), 0.4)
  TEST_REAL_SIMILAR(ids[2].getHits()[0].getScore(), 0.2)
  TEST_REAL_SIMILAR(ids[2].getHits()[1].getScore(), 0.1)

  // Sorting again reads the orientation from B, which is now the first identification with
  // hits (lower is better): A (0.2) before C (0.4) before B (0.5). With mixed orientations the
  // result depends on the order before sorting, as documented.
  tmp.sortPeptideIdentifications();
  TEST_STRING_EQUAL(ids[0].getIdentifier(), "A")
  TEST_STRING_EQUAL(ids[1].getIdentifier(), "C")
  TEST_STRING_EQUAL(ids[2].getIdentifier(), "B")

  // Another input order: now B (lower is better) is the first identification with hits, so
  // A (0.2) before C (0.4) before B (0.5).
  BaseFeature tmp2 = make_feature({b, a, c});
  tmp2.sortPeptideIdentifications();
  const PeptideIdentificationList& ids2 = tmp2.getPeptideIdentifications();
  TEST_EQUAL(ids2.size(), 3)
  TEST_STRING_EQUAL(ids2[0].getIdentifier(), "A")
  TEST_STRING_EQUAL(ids2[1].getIdentifier(), "C")
  TEST_STRING_EQUAL(ids2[2].getIdentifier(), "B")

  // A hit-less identification in front does not decide the orientation (and ends up last).
  PeptideIdentification no_hits;
  no_hits.setIdentifier("N");
  no_hits.setHigherScoreBetter(false);
  BaseFeature tmp3 = make_feature({no_hits, a, b, c});
  tmp3.sortPeptideIdentifications();
  const PeptideIdentificationList& ids3 = tmp3.getPeptideIdentifications();
  TEST_EQUAL(ids3.size(), 4)
  TEST_STRING_EQUAL(ids3[0].getIdentifier(), "B")
  TEST_STRING_EQUAL(ids3[1].getIdentifier(), "C")
  TEST_STRING_EQUAL(ids3[2].getIdentifier(), "A")
  TEST_STRING_EQUAL(ids3[3].getIdentifier(), "N")
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
