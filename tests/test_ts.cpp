#include <optional>

#include "core/fts.h"
#include "core/prop.h"
#include "core/rts.h"
#include "gtest/gtest.h"
#include "smt/available_solvers.h"
#include "utils/exceptions.h"
#include "utils/str_util.h"

using namespace pono;
using namespace smt;
using namespace std;

namespace pono_tests {

class TSUnitTests : public ::testing::Test,
                    public ::testing::WithParamInterface<SolverEnum>
{
 protected:
  void SetUp() override
  {
    // Boolector renames the symbols it is given, so it needs the logging
    // wrapper to report a variable under the name it was made with.
    s = create_solver(GetParam(), GetParam() == BTOR);
    bvsort = s->make_sort(BV, 8);
  }
  SmtSolver s;
  Sort bvsort;
};

TEST_P(TSUnitTests, FTS_IsFunc)
{
  FunctionalTransitionSystem fts(s);
  EXPECT_TRUE(fts.is_functional());

  // state variables without state updates
  // will make the system non-deterministic
  Term x = fts.make_statevar("x", bvsort);
  EXPECT_FALSE(fts.is_deterministic());
  EXPECT_TRUE(fts.is_functional());
  EXPECT_EQ(fts.statevars_with_no_update(), UnorderedTermSet({ x }));

  fts.assign_next(x, s->make_term(BVAdd, x, s->make_term(1, bvsort)));
  EXPECT_TRUE(fts.is_functional());
  EXPECT_TRUE(fts.is_deterministic());
  EXPECT_EQ(fts.is_left_total(), true);
  EXPECT_EQ(fts.statevars_with_no_update().size(), 0);

  fts.add_constraint(fts.make_term(BVUge, x, s->make_term(2, bvsort)));
  // any kind of constrains makes the system non-deterministic
  // TODO need to improve names here
  EXPECT_FALSE(fts.is_deterministic());
  EXPECT_EQ(fts.is_left_total(), false);

  Term y = fts.make_statevar("y", bvsort);
  fts.assign_next(y, y);
  EXPECT_TRUE(fts.is_functional());
  // still can't be deterministic because of the constraint
  EXPECT_FALSE(fts.is_deterministic());
  EXPECT_EQ(fts.statevars_with_no_update().size(), 0);

  Term ynext = fts.make_statevar("y.next", bvsort);
  EXPECT_EQ(fts.statevars_with_no_update(), UnorderedTermSet({ ynext }));

  TransitionSystem ts_copy = fts;
  EXPECT_EQ(fts.is_functional(), ts_copy.is_functional());
  EXPECT_EQ(fts.is_deterministic(), ts_copy.is_deterministic());
  EXPECT_EQ(fts.statevars_with_no_update(), ts_copy.statevars_with_no_update());
  EXPECT_EQ(ts_copy, fts);
  ts_copy.set_init(ts_copy.make_term(Equal, x, ts_copy.make_term(1, bvsort)));
  EXPECT_NE(ts_copy, fts);
}

TEST_P(TSUnitTests, RTS_IsFunc)
{
  RelationalTransitionSystem rts(s);
  EXPECT_FALSE(rts.is_functional());

  // state variables without state updates
  // will make the system non-functional
  Term x = rts.make_statevar("x", bvsort);
  EXPECT_FALSE(rts.is_functional());

  rts.assign_next(x, s->make_term(BVAdd, x, s->make_term(1, bvsort)));
  // Relational transition system is still not functional
  EXPECT_FALSE(rts.is_functional());
  // cannot guarantee determinism if relational
  EXPECT_FALSE(rts.is_deterministic());
  EXPECT_EQ(rts.is_left_total(), true);

  TransitionSystem ts_copy = rts;
  EXPECT_EQ(rts.is_functional(), ts_copy.is_functional());
  EXPECT_EQ(rts.is_deterministic(), ts_copy.is_deterministic());
  EXPECT_EQ(rts.is_left_total(), ts_copy.is_left_total());
  EXPECT_EQ(ts_copy, rts);
  ts_copy.set_init(ts_copy.make_term(Equal, x, ts_copy.make_term(1, bvsort)));
  EXPECT_NE(ts_copy, rts);
}

TEST_P(TSUnitTests, RTS_IsLeftTotal_HierarchicalName)
{
  // Coverage test: is_left_total() builds quantifier param names by
  // concatenating ".param" onto Term::to_string(), which needs desanitizing
  // for names that require SMT-LIB `|...|` quoting (e.g. hierarchical names
  // like SystemVerilog produces, such as "mod.sig[3]"), matching the same
  // fix applied elsewhere. Unlike promote_inputvar() below, the available
  // backends don't validate quantifier param symbols strictly enough for
  // this to reproduce a failure pre-fix, but it still exercises the fixed
  // code path and checks the result is correct.
  RelationalTransitionSystem rts(s);
  Term x = rts.make_statevar("mod.sig[3]", bvsort);
  rts.assign_next(x, s->make_term(BVAdd, x, s->make_term(1, bvsort)));
  std::optional<bool> left_total;
  ASSERT_NO_THROW(left_total = rts.is_left_total());
  EXPECT_EQ(left_total, true);
}

TEST_P(TSUnitTests, RTS_IsLeftTotal_InputsOnly)
{
  // Without state variables, the left-totality query quantifies only the
  // inputs, and trans is left-total iff some input satisfies it.
  RelationalTransitionSystem rts(s);
  Term i = rts.make_inputvar("i", bvsort);
  Term zero = s->make_term(0, bvsort);
  rts.constrain_trans(rts.make_term(Distinct, i, zero));
  EXPECT_EQ(rts.is_left_total(), true);
  rts.constrain_trans(rts.make_term(Equal, i, zero));
  EXPECT_EQ(rts.is_left_total(), false);
}

TEST_P(TSUnitTests, RTS_IsLeftTotal_StateWithoutUpdate)
{
  // A state fixes the value of each of its variables, also of one without an
  // update, whereas an input can take any value that allows a transition. The
  // equality for y' lets the quantified queries be decided by eliminating y'.
  RelationalTransitionSystem rts(s);
  Term x = rts.make_inputvar("x", bvsort);
  Term y = rts.make_statevar("y", bvsort);
  rts.constrain_trans(rts.make_term(Equal, rts.next(y), y));
  rts.constrain_trans(rts.make_term(Distinct, x, s->make_term(0, bvsort)));
  EXPECT_EQ(rts.is_left_total(), true);

  // now the states with x = 0 have no successor
  rts.promote_inputvar(x);
  EXPECT_EQ(rts.statevars_with_no_update(), UnorderedTermSet({ x }));
  EXPECT_EQ(rts.is_left_total(), false);
}

TEST_P(TSUnitTests, FTS_IsLeftTotal_ConstrainedStateWithoutUpdate)
{
  // The constraint also holds over the next states, so trans contains the
  // next-state variable of x, although x has no update.
  FunctionalTransitionSystem fts(s);
  Term x = fts.make_statevar("x", bvsort);
  fts.add_constraint(fts.make_term(Distinct, x, s->make_term(0, bvsort)));
  EXPECT_EQ(fts.statevars_with_no_update(), UnorderedTermSet({ x }));
  EXPECT_EQ(fts.is_left_total(), false);
}

TEST_P(TSUnitTests, RTS_IsLeftTotal_FollowsChanges)
{
  // is_left_total() keeps its result, which must not outlive the
  // transition relation it is for, in the system or in its copies. The
  // equality for x' lets the quantified queries be decided by eliminating x'.
  RelationalTransitionSystem rts(s);
  Term x = rts.make_statevar("x", bvsort);
  rts.constrain_trans(rts.make_term(Equal, rts.next(x), x));
  EXPECT_EQ(rts.is_left_total(), true);
  TransitionSystem copy = rts;
  SmtSolver other_solver = create_solver(GetParam(), GetParam() == BTOR);
  TermTranslator tt(other_solver);
  TransitionSystem translated(rts, tt);
  // x = 0 has no successor
  rts.constrain_trans(rts.make_term(Distinct, x, s->make_term(0, bvsort)));
  EXPECT_EQ(rts.is_left_total(), false);
  EXPECT_EQ(copy.is_left_total(), true);
  EXPECT_EQ(translated.is_left_total(), true);
  copy = rts;
  EXPECT_EQ(copy.is_left_total(), false);
  TransitionSystem translated_after(rts, tt);
  EXPECT_EQ(translated_after.is_left_total(), false);
}

TEST_P(TSUnitTests, RTS_IsLeftTotal_FollowsPromotion)
{
  // Promoting an input leaves trans as it is, but the query then quantifies
  // the variable as a state, so a result from before must not be kept.
  RelationalTransitionSystem rts(s);
  Term i = rts.make_inputvar("i", bvsort);
  Term x = rts.make_statevar("x", bvsort);
  rts.constrain_trans(rts.make_term(Equal, rts.next(x), x));
  rts.constrain_trans(rts.make_term(Distinct, i, s->make_term(0, bvsort)));
  EXPECT_EQ(rts.is_left_total(), true);
  TransitionSystem copy = rts;
  const Term trans = rts.trans();
  rts.promote_inputvar(i);
  EXPECT_EQ(rts.trans(), trans);
  // i = 0 has no successor
  EXPECT_EQ(rts.is_left_total(), false);
  EXPECT_EQ(copy.is_left_total(), true);
}

TEST_P(TSUnitTests, PromoteInputvar_HierarchicalName)
{
  // Regression test: promote_inputvar() builds the next-state symbol's name
  // by concatenating a suffix onto Term::to_string(), which needs
  // desanitizing for names that require SMT-LIB `|...|` quoting.
  FunctionalTransitionSystem fts(s);
  Term iv = fts.make_inputvar("mod.sig[3]", bvsort);
  ASSERT_NO_THROW(fts.promote_inputvar(iv));
  EXPECT_TRUE(fts.is_curr_var(iv));
}

TEST_P(TSUnitTests, FTS_Exceptions)
{
  FunctionalTransitionSystem fts(s);
  Term x = fts.make_statevar("x", bvsort);
  Term xp1_n = fts.next(s->make_term(BVAdd, x, s->make_term(1, bvsort)));
  EXPECT_THROW(fts.assign_next(x, xp1_n), PonoException);
}

TEST_P(TSUnitTests, RTS_Exceptions)
{
  RelationalTransitionSystem rts(s);
  Term x = rts.make_statevar("x", bvsort);
  Term xp1_n = rts.next(s->make_term(BVAdd, x, s->make_term(1, bvsort)));
  EXPECT_THROW(rts.assign_next(x, xp1_n), PonoException);
  EXPECT_NO_THROW(rts.constrain_trans(s->make_term(Equal, rts.next(x), xp1_n)));
}

TEST_P(TSUnitTests, FTS_DefaultCopy)
{
  FunctionalTransitionSystem fts;
  EXPECT_NO_THROW(fts = FunctionalTransitionSystem(s));
  // make sure the terms are not null
  EXPECT_TRUE(fts.init());
  EXPECT_TRUE(fts.trans());
}

TEST_P(TSUnitTests, RTS_Copy)
{
  RelationalTransitionSystem rts(s);

  RelationalTransitionSystem rts2 = rts;
  TransitionSystem ts = rts;
}

TEST_P(TSUnitTests, Prop_Copy)
{
  RelationalTransitionSystem rts(s);
  SafetyProperty p(s, s->make_term(true));

  SafetyProperty p2 = p;
}

TEST_P(TSUnitTests, RTS_ConstrainTrans)
{
  RelationalTransitionSystem rts(s);
  Term x = rts.make_statevar("x", bvsort);
  Term next_x = rts.next(x);
  rts.constrain_trans(rts.make_term(BVUge, x, next_x));
  EXPECT_TRUE(rts.statevars_with_no_update().empty());
}

// Pono marks the variables it adds for itself so the witness printers can
// tell them from the design's, which requires the marker to be on the name
// and the role the caller asked for to still be readable in it.
TEST_P(TSUnitTests, GeneratedVarsCarryTheMarker)
{
  RelationalTransitionSystem rts(s);
  const Term saved = rts.make_generated_statevar("saved", bvsort);
  EXPECT_TRUE(is_generated_name(name_desanitize(saved->to_string())));
  EXPECT_NE(saved->to_string().find("saved"), string::npos);

  const Term x = rts.make_statevar("x", bvsort);
  EXPECT_FALSE(is_generated_name(name_desanitize(x->to_string())));

  // A shadow of another variable names the variable it was derived from.
  const Term loop = rts.make_generated_statevar("loop", x, bvsort);
  EXPECT_TRUE(is_generated_name(name_desanitize(loop->to_string())));
  EXPECT_NE(loop->to_string().find("x"), string::npos);

  // The next-state twin is a shadow like any other, including the one made
  // for a variable the design declared.
  EXPECT_TRUE(is_generated_name(name_desanitize(rts.next(x)->to_string())));
  EXPECT_TRUE(is_generated_name(name_desanitize(rts.next(saved)->to_string())));
}

// A shadow of a compound term is named after the printed term, which carries
// the bars of the symbols in it. No symbol may contain a bar, so the name
// leaves them out.
TEST_P(TSUnitTests, GeneratedVarsOfQuotedTerms)
{
  RelationalTransitionSystem rts(s);
  const Term a = rts.make_statevar("a[0]", bvsort);
  const Term i = rts.make_statevar("i#1", bvsort);
  const Term hist =
      rts.make_generated_statevar("hist_1", rts.make_term(BVAdd, a, i), bvsort);
  const string name = name_desanitize(hist->to_string());
  EXPECT_TRUE(is_generated_name(name));
  EXPECT_EQ(name.find('|'), string::npos);
}

// Asking twice for the same role is not a collision, since the caller cares
// about getting a variable rather than about the name it ends up with.
TEST_P(TSUnitTests, GeneratedVarsMoveAsideForEachOther)
{
  RelationalTransitionSystem rts(s);
  const Term first = rts.make_generated_statevar("monitor", bvsort);
  const Term second = rts.make_generated_statevar("monitor", bvsort);
  EXPECT_NE(first, second);
  EXPECT_TRUE(is_generated_name(name_desanitize(second->to_string())));
}

// A design variable named the way pono names its own would be left out of
// every trace, so it is refused rather than silently dropped.
TEST_P(TSUnitTests, DesignVarsCannotLookGenerated)
{
  RelationalTransitionSystem rts(s);
  const string taken = string(generated_prefix) + "saved";
  EXPECT_THROW(rts.make_statevar(taken, bvsort), PonoException);
  EXPECT_THROW(rts.make_inputvar(taken, bvsort), PonoException);

  // Frontends name a variable they made under a name of their own, which is
  // the other way a design's name reaches the system.
  const Term x = rts.make_statevar("x", bvsort);
  EXPECT_THROW(rts.name_term(taken, x), PonoException);
}

INSTANTIATE_TEST_SUITE_P(ParameterizedSolverTSUnitTests,
                         TSUnitTests,
                         testing::ValuesIn(available_solver_enums()));

}  // namespace pono_tests
