#define CATCH_CONFIG_MAIN
#include <catch2/catch_all.hpp>

#include "frames.hpp"

#include <iostream>

using namespace frames;
using frames::EigenBackend;

constexpr double PI = 3.14159265358979323846;

// ============================================================
// Helpers
// ============================================================

static bool isApprox(const Vector3& a, const Vector3& b, double eps = 1e-9)
{
    return (a - b).norm() < eps;
}

static bool isApprox(const Quaternion& q1, const Quaternion& q2, double eps = 1e-9)
{
    return std::abs(q1.dot(q2)) > (1.0 - eps);
}

namespace {

struct CustomRotation {
    EigenBackend::Quaternion operator()(double, const EigenFrameGraph&) const {
        return EigenBackend::quat_identity();
    }
};

struct CustomTranslation {
    EigenBackend::Vector3 operator()(double, const EigenFrameGraph&) const {
        return EigenBackend::Vector3(1, 2, 3);
    }
};

struct NonConstRotation {
    EigenBackend::Quaternion operator()(double, const EigenFrameGraph&) {
        return EigenBackend::quat_identity();
    }
};

struct NonConstGraphRotation {
    EigenBackend::Quaternion operator()(double, EigenFrameGraph&) const {
        return EigenBackend::quat_identity();
    }
};

struct WrongRotation {
    double operator()(double, const EigenFrameGraph&) const {
        return 0.0;
    }
};

struct MoveOnlyRotation {
    MoveOnlyRotation() = default;
    MoveOnlyRotation(const MoveOnlyRotation&) = delete;
    MoveOnlyRotation& operator=(const MoveOnlyRotation&) = delete;
    MoveOnlyRotation(MoveOnlyRotation&&) = default;
    MoveOnlyRotation& operator=(MoveOnlyRotation&&) = default;

    EigenBackend::Quaternion operator()(double, const EigenFrameGraph&) const {
        return EigenBackend::quat_identity();
    }
};

}

static_assert(RotationStrategy<EigenBackend, CustomRotation>);
static_assert(RotationStrategy<EigenBackend, CustomRotation&>);
static_assert(TranslationStrategy<EigenBackend, CustomTranslation>);
static_assert(TranslationStrategy<EigenBackend, CustomTranslation&>);
static_assert(!RotationStrategy<EigenBackend, NonConstRotation>);
static_assert(!RotationStrategy<EigenBackend, NonConstGraphRotation>);
static_assert(!RotationStrategy<EigenBackend, WrongRotation>);
static_assert(!RotationStrategy<EigenBackend, MoveOnlyRotation>);

// ============================================================
// Tests de base
// ============================================================

TEST_CASE("Root frame is identity", "[basic]")
{
    EigenFrameGraph g;

    REQUIRE(g.size() == 1);

    g.update(0.0);

    Quaternion Q = g.attitude(0, 0);

    CAPTURE(Q);
    REQUIRE(isApprox(Q, EigenBackend::quat_identity()));
}

// ============================================================
// Constant
// ============================================================

TEST_CASE("Constant frame", "[constant]")
{
    EigenFrameGraph g;

    Quaternion q = EigenBackend::quat_identity();
    Vector3 p(1.0, 2.0, 3.0);

    int f = g.add_frame(0,
        ConstantRotation{q},
        ConstantTranslation{p});

    g.update(5.0);

    Quaternion Q = g.attitude(f, 0);
    Vector3 P = g.position(f, 0);

    REQUIRE(isApprox(Q, EigenBackend::quat_identity()));
    REQUIRE(isApprox(P, p));
}

// ============================================================
// Chaîne de transformations
// ============================================================

TEST_CASE("Chain composition", "[composition]")
{
    EigenFrameGraph g;

    int f1 = g.add_frame(0,
        ConstantRotation{EigenBackend::quat_identity()},
        ConstantTranslation{Vector3(1,0,0)});

    int f2 = g.add_frame(f1,
        ConstantRotation{EigenBackend::quat_identity()},
        ConstantTranslation{Vector3(0,1,0)});
    
    g.update(0.0);

    Vector3 p = g.position(f2, 0);

    CAPTURE(p);
    REQUIRE(isApprox(p, Vector3(1,1,0)));

    g.update(7.0);

    REQUIRE(isApprox(p, Vector3(1,1,0)));
}

// ============================================================
// Sampled interpolation
// ============================================================

TEST_CASE("Sampled translation", "[sampled]")
{
    EigenFrameGraph g;

    SampledTranslation st({0.0, 10.0}, {Vector3(0,0,0), Vector3(10,0,0)});

    int f = g.add_frame(0,
        ConstantRotation{EigenBackend::quat_identity()},
        st);
    
    for (int i = 0; i <= 10; ++i) {
        Vector3 p = g.eval_translation(i, f);
        CAPTURE(i);
        CAPTURE(p);
        REQUIRE(isApprox(Vector3(i, 0., 0.), p));
    }

    for (int i = 0; i <= 10; ++i) {
        g.update(i);
        CAPTURE(i);
        Vector3 p = g.position(f, 0);
        REQUIRE(isApprox(Vector3(i, 0., 0.), p));
    }
}

TEST_CASE("Sampled translation with epoch", "[sampled]")
{
    EigenFrameGraph g;

    SampledTranslation st({0.0, 10.0}, {Vector3(0,0,0), Vector3(10,0,0)}, 5.0);

    int f = g.add_frame(0,
        ConstantRotation{EigenBackend::quat_identity()},
        st);
    
    for (int i = 0; i <= 10; ++i) {
        Vector3 p = g.eval_translation(i + 5.0, f);
        CAPTURE(i);
        CAPTURE(p);
        REQUIRE(isApprox(Vector3(i, 0., 0.), p));
    }

    for (int i = 0; i <= 10; ++i) {
        g.update(i + 5.0);
        CAPTURE(i);
        Vector3 p = g.position(f, 0);
        REQUIRE(isApprox(Vector3(i, 0., 0.), p));
    }
}

// ============================================================
// Rotation interpolation
// ============================================================

TEST_CASE("Sampled rotation", "[sampled]")
{
    EigenFrameGraph g;

    SampledRotation sr({0.0, 1.0}, {EigenBackend::quat_identity(), Quaternion(Eigen::AngleAxisd(PI, Vector3::UnitZ()))});

    int f = g.add_frame(0, sr, ConstantTranslation{EigenBackend::vec_zero()});

    g.update(0.5);

    Quaternion q = g.attitude(f, 0);

    REQUIRE(std::abs(q.angularDistance(
        Quaternion(Eigen::AngleAxisd(PI/2, Vector3::UnitZ()))
    )) < 1e-6);
}

TEST_CASE("Sampled rotation with epoch", "[sampled]")
{
    EigenFrameGraph g;

    SampledRotation sr({0.0, 1.0}, {EigenBackend::quat_identity(), Quaternion(Eigen::AngleAxisd(PI, Vector3::UnitZ()))}, 3.0);

    int f = g.add_frame(0, sr, ConstantTranslation{EigenBackend::vec_zero()});

    g.update(0.5+3.0);

    Quaternion q = g.attitude(f, 0);

    REQUIRE(std::abs(q.angularDistance(
        Quaternion(Eigen::AngleAxisd(PI/2, Vector3::UnitZ()))
    )) < 1e-6);
}

// ============================================================
// Snapshot (FixedAtEpoch via node)
// ============================================================

TEST_CASE("FixedAtEpochTranslation", "[fixed_at_epoch]")
{
    EigenFrameGraph g;

    // R1 bouge
    SampledTranslation st({0.0, 10.0}, {Vector3(0,0,0), Vector3(10,0,0)});

    int R1 = g.add_frame(0,
        ConstantRotation{EigenBackend::quat_identity()},
        st);

    // snapshot à t0 = 5
    double t0 = 5.0;

    g.update(2.0);

    FixedAtEpochTranslation ft(t0, 1, g);

    int R2 = g.add_frame(
        1,
        ConstantRotation{EigenBackend::quat_identity()},
        ft
    );

    for (int i = 0; i < 11; ++i) {
        g.update(i);
        Vector3 p = g.position(R2, 0);
        CAPTURE(p);
        CAPTURE(i);
        REQUIRE(isApprox(p, Vector3(5, 0, 0)));
        REQUIRE(isApprox(g.position(R2, 0), g.position(R1, 0)) == (i == 5));
    }
}

TEST_CASE("FixedAtEpochTranslation with rotating parent", "[fixed_at_epoch][regression]")
{
    EigenFrameGraph g;

    const double t0 = 5.0;
    int R1 = g.add_frame(
        0,
        SampledRotation(
            {0.0, 10.0},
            {
                EigenBackend::quat_identity(),
                Quaternion(Eigen::AngleAxisd(PI, Vector3::UnitZ()))
            }),
        SampledTranslation(
            {0.0, 10.0},
            {Vector3(0,0,0), Vector3(10,0,0)}));

    g.update(2.0);

    int R2 = g.add_frame(
        R1,
        ConstantRotation{EigenBackend::quat_identity()},
        FixedAtEpochTranslation(t0, R1, g));

    for (int i = 0; i < 11; ++i) {
        g.update(i);
        Vector3 p = g.position(R2, 0);
        CAPTURE(p);
        CAPTURE(i);
        REQUIRE(isApprox(p, Vector3(5, 0, 0)));
    }
}

TEST_CASE("FixedAtEpochRotation", "[fixed_at_epoch]")
{
    EigenFrameGraph g;

    // R1 tourne autour de Z de 0 → PI
    SampledRotation sr(
        {0.0, 10.0},
        {
            EigenBackend::quat_identity(),
            Quaternion(Eigen::AngleAxisd(PI, Vector3::UnitZ()))
        }
    );

    int R1 = g.add_frame(
        0,
        sr,
        ConstantTranslation{EigenBackend::vec_zero()}
    );

    // snapshot à t0 = 5 → rotation = PI/2
    double t0 = 5.0;

    g.update(2.0);

    FixedAtEpochRotation fr(t0, R1, g);

    int R2 = g.add_frame(
        R1,
        fr,
        ConstantTranslation{EigenBackend::vec_zero()}
    );

    for (int i = 0; i < 11; ++i) {
        g.update(i);

        Quaternion q = g.attitude(R2, 0);

        CAPTURE(i);
        // attendu : rotation constante = PI/2 autour de Z
        Quaternion expected(
            Eigen::AngleAxisd(PI/2, Vector3::UnitZ())
        );

        REQUIRE(isApprox(q, expected));

        // égal à R1 uniquement à t0
        bool same = isApprox(g.attitude(R2, 0), g.attitude(R1, 0));

        REQUIRE(same == (i == 5));
    }
}

// ============================================================
// Transform cohérence
// ============================================================

TEST_CASE("Complex chain composition", "[compositon]")
{
    EigenFrameGraph g;

    int f1 = g.add_frame(0,
        ConstantRotation{EigenBackend::quat_identity()},
        ConstantTranslation{Vector3(1,0,0)});

    int f2 = g.add_frame(0,
        ConstantRotation{EigenBackend::quat_identity()},
        ConstantTranslation{Vector3(0,1,0)});

    g.update(9.0);

    Vector3 p = g.position(f1, f2);

    CAPTURE(p);
    REQUIRE(isApprox(p, Vector3(1,-1,0)));
}
TEST_CASE("Recycled frame ID is detached from its former parent", "[graph][regression]") {
    Graph g;
    bool reuse = false;
    const int root = g.add_node(-1, reuse);
    const int a = g.add_node(root, reuse);
    const int b = g.add_node(root, reuse);
    const int child = g.add_node(a, reuse);
    g.remove_subtree(child);
    REQUIRE(g.children(a).empty());
    const int recycled = g.add_node(b, reuse);
    REQUIRE(recycled == child);
    g.remove_subtree(a);
    CHECK(g.is_alive(recycled));
    CHECK(g.parent(recycled) == b);
    CHECK_THROWS(g.remove_subtree(root));
}

TEST_CASE("Graph rejects invalid parent references", "[graph][regression]") {
    Graph g;
    bool reuse = false;
    const int root = g.add_node(-1, reuse);
    const int parent = g.add_node(root, reuse);
    g.remove_subtree(parent);

    CHECK_THROWS_AS(g.add_node(-2, reuse), std::invalid_argument);
    CHECK_THROWS_AS(g.add_node(-1, reuse), std::invalid_argument);
    CHECK_THROWS_AS(g.add_node(parent, reuse), std::invalid_argument);
    CHECK_THROWS_AS(g.add_node(g.size(), reuse), std::invalid_argument);
    CHECK(g.size() == 2);
    CHECK(g.is_alive(root));
    CHECK(g.children(root).empty());
    CHECK_FALSE(g.is_alive(-1));
    CHECK_FALSE(g.is_alive(g.size()));
}

TEST_CASE("FrameGraph rejects stale parents and recycles IDs safely", "[graph][regression]") {
    EigenFrameGraph g;
    auto add = [&g](int parent, const Vector3& position) {
        return g.add_frame(
            parent,
            ConstantRotation{EigenBackend::quat_identity()},
            ConstantTranslation{position});
    };

    const int parent = add(0, Vector3(1, 0, 0));
    g.remove_frame(parent);
    CHECK_THROWS_AS(add(parent, Vector3::Zero()), std::invalid_argument);
    CHECK_THROWS_AS(add(-2, Vector3::Zero()), std::invalid_argument);
    CHECK(g.size() == 2);

    const int recycled = add(0, Vector3(4, 5, 6));
    CHECK(recycled == parent);
    g.update(0.0);
    CHECK(isApprox(g.position(recycled, 0), Vector3(4, 5, 6)));
}

TEST_CASE("Graph enforces a single root", "[graph][regression]") {
    Graph g;
    bool reuse = false;

    CHECK_THROWS_AS(g.add_node(0, reuse), std::invalid_argument);
    const int root = g.add_node(-1, reuse);
    CHECK(root == 0);
    CHECK_THROWS_AS(g.add_node(-1, reuse), std::invalid_argument);
    CHECK(g.size() == 1);
    CHECK(g.is_alive(root));
}

TEST_CASE("Graph removes complete subtrees before recycling IDs", "[graph][regression]") {
    Graph g;
    bool reuse = false;
    const int root = g.add_node(-1, reuse);
    const int a = g.add_node(root, reuse);
    const int b = g.add_node(root, reuse);
    const int c = g.add_node(a, reuse);
    const int d = g.add_node(c, reuse);

    const auto removed = g.remove_subtree(a);
    CHECK(removed.size() == 3);
    CHECK_FALSE(g.is_alive(a));
    CHECK_FALSE(g.is_alive(c));
    CHECK_FALSE(g.is_alive(d));
    CHECK(g.is_alive(root));
    CHECK(g.is_alive(b));
    CHECK(g.children(root) == std::vector<int>{b});
    CHECK(g.remove_subtree(a).empty());
    CHECK_THROWS_AS(g.remove_subtree(root), std::invalid_argument);

    const int recycled = g.add_node(b, reuse);
    CHECK(recycled == d);
    CHECK(g.is_alive(recycled));
    CHECK(g.parent(recycled) == b);
    CHECK(g.children(b) == std::vector<int>{recycled});
}

TEST_CASE("Adding a frame invalidates cache at the same epoch", "[cache][regression]") {
    EigenFrameGraph g;
    g.update(2.0);
    REQUIRE(g.is_updated(2.0));
    const int f = g.add_frame(0, ConstantRotation{EigenBackend::quat_identity()}, ConstantTranslation{Vector3(1,2,3)});
    CHECK_FALSE(g.is_updated(2.0));
    CHECK(isApprox(g.get_position(2.0, f), Vector3(1,2,3)));
    g.update(2.0);
    CHECK(g.is_updated(2.0));
    CHECK(isApprox(g.position(f, 0), Vector3(1,2,3)));
}

TEST_CASE("Three-frame position uses destination axes", "[frames][regression]") {
    EigenFrameGraph g;
    const Quaternion q(Eigen::AngleAxisd(PI/2, Vector3::UnitZ()));
    const int a = g.add_frame(0, ConstantRotation{EigenBackend::quat_identity()}, ConstantTranslation{Vector3(1,0,0)});
    const int c = g.add_frame(0, ConstantRotation{q}, ConstantTranslation{Vector3(0,0,0)});
    g.update(0.0);
    CHECK(isApprox(g.position(a, 0, c), Vector3(0,-1,0)));
}

TEST_CASE("Nested transforms compose in parent-local order", "[composition][regression]") {
    EigenFrameGraph g;
    const Quaternion quarter_turn(Eigen::AngleAxisd(PI / 2, Vector3::UnitZ()));
    const int a = g.add_frame(0, ConstantRotation{quarter_turn}, ConstantTranslation{Vector3(1, 0, 0)});
    const int b = g.add_frame(a, ConstantRotation{quarter_turn}, ConstantTranslation{Vector3(1, 0, 0)});
    const int c = g.add_frame(b, ConstantRotation{EigenBackend::quat_identity()}, ConstantTranslation{Vector3(1, 0, 0)});
    g.update(0.0);

    const Quaternion half_turn(Eigen::AngleAxisd(PI, Vector3::UnitZ()));
    CHECK(isApprox(g.attitude(b, 0), half_turn));
    CHECK(isApprox(g.position(b, 0), Vector3(1, 1, 0)));
    CHECK(isApprox(g.position(c, 0), Vector3(0, 1, 0)));
    CHECK(isApprox(g.position(a, b), Vector3(0, 1, 0)));
    CHECK(isApprox(g.attitude(a, b), Quaternion(Eigen::AngleAxisd(-PI / 2, Vector3::UnitZ()))));
}

TEST_CASE("FrameGraph copy is independent", "[graph][copy]") {
    EigenFrameGraph original;
    const int frame = original.add_frame(
        0,
        ConstantRotation{EigenBackend::quat_identity()},
        ConstantTranslation{Vector3(1, 2, 3)}
    );
    original.update(1.0);
    const int original_size = original.size();
    REQUIRE(original.is_updated(1.0));

    EigenFrameGraph copy(original);
    CHECK(copy.size() == original_size);
    CHECK(copy.get_parent(frame) == 0);
    CHECK_FALSE(copy.is_updated(1.0));

    const int copy_frame = copy.add_frame(
        0,
        ConstantRotation{EigenBackend::quat_identity()},
        ConstantTranslation{Vector3(4, 5, 6)}
    );
    CHECK(copy.size() == original_size + 1);
    CHECK(original.size() == original_size);
    CHECK(original.is_updated(1.0));

    copy.update(2.0);
    CHECK(copy.is_updated(2.0));
    CHECK(original.is_updated(1.0));
    CHECK(isApprox(copy.get_position(2.0, frame), Vector3(1, 2, 3)));
    CHECK(isApprox(copy.get_position(2.0, copy_frame), Vector3(4, 5, 6)));

    EigenFrameGraph assigned;
    assigned = original;
    CHECK(assigned.size() == original_size);
    CHECK_FALSE(assigned.is_updated(1.0));
    assigned.update(1.0);
    CHECK(isApprox(assigned.get_position(1.0, frame), Vector3(1, 2, 3)));
    assigned.remove_frame(frame);
    CHECK_FALSE(assigned.is_alive(frame));
    CHECK(original.is_alive(frame));
}

TEST_CASE("FrameGraph copy preserves sampled strategies", "[sampled][copy]") {
    EigenFrameGraph original;
    const std::vector<double> times{0.0, 1.0};
    const std::vector<Vector3> positions{
        Vector3(0, 0, 0),
        Vector3(2, 0, 0)
    };
    const int frame = original.add_frame(
        0,
        ConstantRotation{EigenBackend::quat_identity()},
        SampledTranslation{times, positions}
    );
    const std::vector<Quaternion> rotations{
        EigenBackend::quat_identity(),
        Quaternion(Eigen::AngleAxisd(PI, Vector3::UnitZ()))
    };
    const int rotation_frame = original.add_frame(
        0,
        BSampledRotation<EigenBackend>{times, rotations},
        ConstantTranslation{EigenBackend::vec_zero()}
    );
    original.update(0.5);

    EigenFrameGraph copy(original);
    copy.update(0.5);
    CHECK(isApprox(copy.get_rotation(0.5, rotation_frame),
        Quaternion(Eigen::AngleAxisd(PI / 2, Vector3::UnitZ()))));
    CHECK(isApprox(original.get_rotation(0.5, rotation_frame),
        Quaternion(Eigen::AngleAxisd(PI / 2, Vector3::UnitZ()))));
    CHECK(isApprox(copy.get_position(0.5, frame), Vector3(1, 0, 0)));
    CHECK(isApprox(original.get_position(0.5, frame), Vector3(1, 0, 0)));

    EigenFrameGraph assigned;
    assigned = original;
    assigned.update(0.5);
    CHECK(isApprox(assigned.get_rotation(0.5, rotation_frame),
        Quaternion(Eigen::AngleAxisd(PI / 2, Vector3::UnitZ()))));
    CHECK(isApprox(assigned.get_position(0.5, frame), Vector3(1, 0, 0)));

    copy.remove_frame(frame);
    CHECK(original.is_alive(frame));
    CHECK(isApprox(original.get_position(0.5, frame), Vector3(1, 0, 0)));
}

TEST_CASE("Custom structs work as strategies", "[concepts][custom]") {
    EigenFrameGraph graph;
    CustomRotation rotation;
    CustomTranslation translation;

    const int lvalue_frame = graph.add_frame(0, rotation, translation);
    const int rvalue_frame = graph.add_frame(0, CustomRotation{}, CustomTranslation{});
    graph.update(0.0);

    CHECK(isApprox(graph.get_position(0.0, lvalue_frame), Vector3(1, 2, 3)));
    CHECK(isApprox(graph.get_position(0.0, rvalue_frame), Vector3(1, 2, 3)));

    EigenFrameGraph copy(graph);
    copy.update(0.0);
    CHECK(isApprox(copy.get_position(0.0, lvalue_frame), Vector3(1, 2, 3)));
    CHECK(isApprox(copy.get_position(0.0, rvalue_frame), Vector3(1, 2, 3)));

    EigenFrameGraph assigned;
    assigned = graph;
    assigned.update(0.0);
    CHECK(isApprox(assigned.get_position(0.0, lvalue_frame), Vector3(1, 2, 3)));
    CHECK(isApprox(assigned.get_position(0.0, rvalue_frame), Vector3(1, 2, 3)));
}
