// C2 cubic Hermite interpolation with optionally free POINT coordinates and shape constraints.
// Compile: g++ -std=c++17 -O2 c2_hermite_config.cpp -o curves
// Run:     ./curves constraints.txt
// Outputs: curve.csv, curvature.csv, curve.svg and prints constraint diagnostics.
//
// IMPORTANT MATHEMATICAL LIMITATION:
// For fully fixed interpolation points and knot times, a C2 piecewise cubic interpolant
// has only TWO FREE TANGENT VECTORS (four scalar degrees of freedom).
// Explicitly free point coordinates add optimization degrees of freedom.
// Therefore arbitrary tangents, curvatures and inequalities cannot necessarily
// be simultaneously enforced. This program keeps C2 exact and minimizes soft
// targets/inequality violations. Optionally, interior knots may move away from
// their anchors to provide more shape freedom (then anchors are not interpolated
// exactly). Open cubic mode inserts two implicit support knots.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <cctype>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <array>
#include <random>
using namespace std;

struct Vec { double x=0,y=0; };
Vec operator+(Vec a,Vec b){return {a.x+b.x,a.y+b.y};}
Vec operator-(Vec a,Vec b){return {a.x-b.x,a.y-b.y};}
Vec operator*(Vec a,double s){return {a.x*s,a.y*s};}
Vec operator/(Vec a,double s){return {a.x/s,a.y/s};}
double norm2(Vec v){return v.x*v.x+v.y*v.y;}
double dot(Vec a,Vec b){return a.x*b.x+a.y*b.y;}
double cross(Vec a,Vec b){return a.x*b.y-a.y*b.x;}

struct TangentTarget { double u; Vec v; double weightX, weightY; }; // Derivative wrt knot parameter u
struct CurvatureTarget { double u, kappa, weight; }; // Signed geometric curvature
struct DerivativeBound { double from,to; char component; double lower,upper,weight; };
// Segment index i refers to the interval [POINT i, POINT i+1], even with free times.
struct SegmentDerivativeBound { int index; char component; double lower,upper,weight; };
struct SegmentDerivativeTarget { int index; char component; double target,weight; };
struct PositionIntervalBound { double from,to; char component; double lower,upper,weight; };
struct SegmentPositionBound { int index; char component; double lower,upper,weight; };
struct AboveCurve { double from,to,margin,weight; };
struct AverageSpeed { double from,to,lower,upper,weight; }; // arc length / elapsed time
struct AverageVelocity { double from,to,lower,upper,weight; char axis; }; // signed displacement / elapsed time
 // y >= referenceY(x) + margin

// All user settings and constraints are read from constraints.txt.
vector<Vec> points;
vector<double> knots; // initial / explicit knot times, updated after optimization
vector<bool> freeTime;
double totalTime=-1.0;
double minSegmentTime=0.001;
struct TimeBound {int index; double lower,upper,weight;};
vector<TimeBound> timeBounds;
struct TimeGroup {int first,last; double start,end;};
vector<TimeGroup> timeGroups;

// true means this coordinate is optimized; false means fixed exactly.
vector<bool> freeX, freeY;
struct PositionBound { double u; char component; double lower, upper, weight; };
vector<PositionBound> positionBounds;
struct WaypointBound { int index; char component; double lower,upper,weight; bool hard=false; };
vector<WaypointBound> waypointBounds;
vector<PositionIntervalBound> positionIntervalBounds;
vector<SegmentPositionBound> segmentPositionBounds;
bool allowInteriorPointMovement = false;
bool periodicC2 = false; // exactly periodic position, velocity, acceleration
bool openC2 = false; // open CUBIC C2 path with exact endpoint derivatives
struct EndpointC2 { bool present=false; Vec velocity, acceleration; };
EndpointC2 startC2, endC2;
int flatStanceSegment = -1;
double flatStanceHeight = 0.0;
double flatFeasibilityError = 0.0;
double anchorWeight = 50.0;
double jerkWeight = 0.0; // Jerk regularization weight
// TWO-LINK PLANAR serial leg. Hip is FIXED in this model; x right, y up.
// A true 3-bar / four-bar / slider-crank mechanism requires its own geometry and actuator Jacobian.
struct LegParameters {
    bool enabled=false;
    double l1=0.23,l2=0.23,m1=0.35,m2=0.25,lc1=0.115,lc2=0.115;
    double I1=0.0015,I2=0.0010,mp=0.0,g=9.81,hipX=0,hipY=0;
    int elbow=1; // +1 or -1 inverse kinematics branch
    double energyWeight=1.0,efficiency=1.0,forceX=0,forceY=0;
    // positive power: no regen credited; absolute power: both positive and negative work cost
    string mode="positive";
    double singularityWeight=1000,limitWeight=1000;
    double q1min=-1e100,q1max=1e100,q2min=-1e100,q2max=1e100;
    double speedLimit=1e100,torqueLimit=1e100;
} leg;

vector<TangentTarget> tangentTargets;
vector<CurvatureTarget> curvatureTargets;
vector<DerivativeBound> derivativeBounds;
vector<SegmentDerivativeBound> segmentDerivativeBounds;
vector<SegmentDerivativeTarget> segmentDerivativeTargets;
vector<AboveCurve> aboveConstraints;
vector<AverageSpeed> averageSpeedConstraints;
vector<AverageVelocity> averageVelocityConstraints;
int samplesPerSegment = 80;
int optimizerSteps = 900;
// referenceY(x) = a + b*x + c*x*x + amplitude*sin(frequency*x + phase)
double refA=0.20,refB=0.12,refC=0,refAmp=0.08,refFreq=2,refPhase=0;
double referenceY(double x){return refA+refB*x+refC*x*x+refAmp*sin(refFreq*x+refPhase);}

string lower(string a){for(char &c:a)c=char(tolower((unsigned char)c));return a;}
bool isFree(string a){a=lower(a);return a=="free" || a=="*" || a=="none";}
double parseNumber(const string& token){
    if(lower(token)=="inf" || token=="+inf")return 1e100;
    if(lower(token)=="-inf")return -1e100;
    size_t pos=0;double v=stod(token,&pos);
    if(pos!=token.size() || !isfinite(v))throw runtime_error("Invalid number: "+token);
    return v;
}
double parseBound(string x,bool lowerBound){return isFree(x)?(lowerBound?-1e100:1e100):parseNumber(x);}
void loadConfig(const string& filename){
    ifstream f(filename);
    if(!f)throw runtime_error("Cannot open configuration file: "+filename);
    string line;int lineNo=0;
    while(getline(f,line)){
        ++lineNo;
        auto hash=line.find('#');if(hash!=string::npos)line.resize(hash);
        istringstream in(line);string key;if(!(in>>key))continue;
        key=lower(key);
        vector<string> t;string token;while(in>>token)t.push_back(token);
        auto require=[&](size_t n){if(t.size()!=n)throw runtime_error("Line "+to_string(lineNo)+": "+key+" expects "+to_string(n)+" arguments");};
        try{
            if(key=="flat_stance"){
                require(2);flatStanceSegment=stoi(t[0]);flatStanceHeight=parseNumber(t[1]);
            }else if(key=="c2"){
                require(0);openC2=true;
            }else if(key=="endpoint_c2"){
                require(5);EndpointC2 &e=(lower(t[0])=="start"?startC2:endC2);
                if(lower(t[0])!="start" && lower(t[0])!="end")throw runtime_error("ENDPOINT_C2 expects start or end");
                e.present=true;e.velocity={parseNumber(t[1]),parseNumber(t[2])};
                e.acceleration={parseNumber(t[3]),parseNumber(t[4])};
            }else if(key=="periodic"){
                require(1);if(lower(t[0])!="c2")throw runtime_error("Use PERIODIC C2");periodicC2=true;
            }else if(key=="point"){
                require(3);
                knots.push_back(isFree(t[0])?numeric_limits<double>::quiet_NaN():parseNumber(t[0]));
                freeTime.push_back(isFree(t[0]));
                freeX.push_back(isFree(t[1])); freeY.push_back(isFree(t[2]));
                points.push_back({isFree(t[1])?0.0:parseNumber(t[1]),
                                  isFree(t[2])?0.0:parseNumber(t[2])});
            }else if(key=="total_time"){
                require(1);totalTime=parseNumber(t[0]);if(totalTime<=0)throw runtime_error("TOTAL_TIME must be positive");
            }else if(key=="min_segment_time"){
                require(1);minSegmentTime=parseNumber(t[0]);if(minSegmentTime<=0)throw runtime_error("MIN_SEGMENT_TIME must be positive");
            }else if(key=="time_bound"){
                require(4);int idx=stoi(t[0]);
                timeBounds.push_back({idx,parseBound(t[1],true),parseBound(t[2],false),parseNumber(t[3])});
            }else if(key=="tangent"){
                require(4);
                // TANGENT u dx_du|free dy_du|free weight. The weight applies to specified components only.
                tangentTargets.push_back({parseNumber(t[0]),{isFree(t[1])?0:parseNumber(t[1]),isFree(t[2])?0:parseNumber(t[2])},isFree(t[1])?0:parseNumber(t[3]),isFree(t[2])?0:parseNumber(t[3])});
            }else if(key=="tangent_xy"){
                require(5);
                // TANGENT_XY u dx_du|free dy_du|free weight_x weight_y
                tangentTargets.push_back({parseNumber(t[0]),{isFree(t[1])?0:parseNumber(t[1]),isFree(t[2])?0:parseNumber(t[2])},isFree(t[1])?0:parseNumber(t[3]),isFree(t[2])?0:parseNumber(t[4])});
            }else if(key=="curvature"){
                require(3);curvatureTargets.push_back({parseNumber(t[0]),parseNumber(t[1]),parseNumber(t[2])});
            }else if(key=="derivative"){
                require(6);string axis=lower(t[2]);if(axis!="x"&&axis!="y")throw runtime_error("derivative axis must be x or y");
                derivativeBounds.push_back({parseNumber(t[0]),parseNumber(t[1]),axis[0],parseBound(t[3],true),parseBound(t[4],false),parseNumber(t[5])});
            }else if(key=="segment_derivative_bound"){
                require(5);size_t used=0;int idx=stoi(t[0],&used);
                if(used!=t[0].size())throw runtime_error("SEGMENT_DERIVATIVE_BOUND index must be an integer");
                string axis=lower(t[1]);if(axis!="x"&&axis!="y")throw runtime_error("SEGMENT_DERIVATIVE_BOUND axis must be x or y");
                segmentDerivativeBounds.push_back({idx,axis[0],parseBound(t[2],true),parseBound(t[3],false),parseNumber(t[4])});
            }else if(key=="segment_derivative_target"){
                require(4);size_t used=0;int idx=stoi(t[0],&used);
                if(used!=t[0].size())throw runtime_error("SEGMENT_DERIVATIVE_TARGET index must be an integer");
                string axis=lower(t[1]);if(axis!="x"&&axis!="y")throw runtime_error("SEGMENT_DERIVATIVE_TARGET axis must be x or y");
                segmentDerivativeTargets.push_back({idx,axis[0],parseNumber(t[2]),parseNumber(t[3])});
            }else if(key=="position_bound"){
                require(5);string axis=lower(t[1]);
                if(axis!="x"&&axis!="y")throw runtime_error("POSITION_BOUND axis must be x or y");
                positionBounds.push_back({parseNumber(t[0]),axis[0],parseBound(t[2],true),parseBound(t[3],false),parseNumber(t[4])});
            }else if(key=="position_interval_bound"){
                require(6);string axis=lower(t[2]);
                if(axis!="x"&&axis!="y")throw runtime_error("POSITION_INTERVAL_BOUND axis must be x or y");
                positionIntervalBounds.push_back({parseNumber(t[0]),parseNumber(t[1]),axis[0],parseBound(t[3],true),parseBound(t[4],false),parseNumber(t[5])});
            }else if(key=="segment_position_bound"){
                require(5);size_t used=0;int idx=stoi(t[0],&used);
                if(used!=t[0].size())throw runtime_error("SEGMENT_POSITION_BOUND index must be an integer");
                string axis=lower(t[1]);if(axis!="x"&&axis!="y")throw runtime_error("SEGMENT_POSITION_BOUND axis must be x or y");
                segmentPositionBounds.push_back({idx,axis[0],parseBound(t[2],true),parseBound(t[3],false),parseNumber(t[4])});
            }else if(key=="waypoint_bound"){
                require(5);
                size_t consumed=0;int idx=stoi(t[0],&consumed);
                if(consumed!=t[0].size())throw runtime_error("WAYPOINT_BOUND index must be integer");
                string axis=lower(t[1]);
                if(axis!="x"&&axis!="y")throw runtime_error("WAYPOINT_BOUND axis must be x or y");
                bool hard=lower(t[4])=="hard";
                double weight=hard?0.0:parseNumber(t[4]);
                waypointBounds.push_back({idx,axis[0],parseBound(t[2],true),parseBound(t[3],false),weight,hard});
            }else if(key=="above"){
                require(4);aboveConstraints.push_back({parseNumber(t[0]),parseNumber(t[1]),parseNumber(t[2]),parseNumber(t[3])});
            }else if(key=="average_speed"){
                require(4);double v=parseNumber(t[2]);
                averageSpeedConstraints.push_back({parseNumber(t[0]),parseNumber(t[1]),v,v,parseNumber(t[3])});
            }else if(key=="average_speed_bound"){
                require(5);
                averageSpeedConstraints.push_back({parseNumber(t[0]),parseNumber(t[1]),parseBound(t[2],true),parseBound(t[3],false),parseNumber(t[4])});
            }else if(key=="average_velocity"){
                require(5);string axis=lower(t[2]);if(axis!="x"&&axis!="y")throw runtime_error("AVERAGE_VELOCITY axis must be x or y");
                double v=parseNumber(t[3]);
                averageVelocityConstraints.push_back({parseNumber(t[0]),parseNumber(t[1]),v,v,parseNumber(t[4]),axis[0]});
            }else if(key=="average_velocity_bound"){
                require(6);string axis=lower(t[2]);if(axis!="x"&&axis!="y")throw runtime_error("AVERAGE_VELOCITY_BOUND axis must be x or y");
                averageVelocityConstraints.push_back({parseNumber(t[0]),parseNumber(t[1]),parseBound(t[3],true),parseBound(t[4],false),parseNumber(t[5]),axis[0]});
            }else if(key=="reference"){
                require(6);refA=parseNumber(t[0]);refB=parseNumber(t[1]);refC=parseNumber(t[2]);refAmp=parseNumber(t[3]);refFreq=parseNumber(t[4]);refPhase=parseNumber(t[5]);
            }else if(key=="move_points"){
                require(1);auto v=lower(t[0]);if(v!="true"&&v!="false")throw runtime_error("move_points expects true or false");allowInteriorPointMovement=(v=="true");
            }else if(key=="anchor_weight"){
                require(1);anchorWeight=parseNumber(t[0]);
            }else if(key=="minimize_jerk"){
                require(1);jerkWeight=parseNumber(t[0]);
                if(jerkWeight<0)throw runtime_error("MINIMIZE_JERK must be >= 0");
            }else if(key=="leg_model"){
                require(1);if(lower(t[0])!="2r")throw runtime_error("LEG_MODEL currently supports only 2R");leg.enabled=true;
            }else if(key=="leg_lengths"){
                require(2);leg.l1=parseNumber(t[0]);leg.l2=parseNumber(t[1]);
            }else if(key=="leg_masses"){
                require(3);leg.m1=parseNumber(t[0]);leg.m2=parseNumber(t[1]);leg.mp=parseNumber(t[2]);
            }else if(key=="leg_com"){
                require(2);leg.lc1=parseNumber(t[0]);leg.lc2=parseNumber(t[1]);
            }else if(key=="leg_inertia"){
                require(2);leg.I1=parseNumber(t[0]);leg.I2=parseNumber(t[1]);
            }else if(key=="hip_origin"){
                require(2);leg.hipX=parseNumber(t[0]);leg.hipY=parseNumber(t[1]);
            }else if(key=="gravity"){
                require(1);leg.g=parseNumber(t[0]);
            }else if(key=="ik_branch"){
                require(1);leg.elbow=stoi(t[0]);if(abs(leg.elbow)!=1)throw runtime_error("IK_BRANCH must be 1 or -1");
            }else if(key=="power_objective"){
                require(3);leg.mode=lower(t[0]);if(leg.mode!="positive"&&leg.mode!="absolute")throw runtime_error("POWER_OBJECTIVE mode must be positive or absolute");
                leg.energyWeight=parseNumber(t[1]);leg.efficiency=parseNumber(t[2]);leg.enabled=true;
            }else if(key=="foot_force"){
                require(2);leg.forceX=parseNumber(t[0]);leg.forceY=parseNumber(t[1]);
            }else if(key=="joint_limits"){
                require(4);leg.q1min=parseBound(t[0],true);leg.q1max=parseBound(t[1],false);leg.q2min=parseBound(t[2],true);leg.q2max=parseBound(t[3],false);
            }else if(key=="motor_limits"){
                require(2);leg.torqueLimit=parseNumber(t[0]);leg.speedLimit=parseNumber(t[1]);
            }else if(key=="leg_penalty"){
                require(2);leg.singularityWeight=parseNumber(t[0]);leg.limitWeight=parseNumber(t[1]);
            }else if(key=="samples_per_segment"){
                require(1);samplesPerSegment=stoi(t[0]);
            }else if(key=="optimizer_steps"){
                require(1);optimizerSteps=stoi(t[0]);
            }else throw runtime_error("Unknown keyword: "+key);
        }catch(const exception& e){throw runtime_error("Config line "+to_string(lineNo)+": "+e.what());}
    }
    if(points.size()<2 || points.size()!=knots.size())throw runtime_error("Need at least two POINT lines");
    if(freeTime.front())throw runtime_error("First POINT time must be numeric (usually 0)");
    if(totalTime>0){
        double end=knots.front()+totalTime;
        if(!freeTime.back() && abs(knots.back()-end)>1e-8)throw runtime_error("Final POINT time conflicts with TOTAL_TIME");
        knots.back()=end;freeTime.back()=false;
    }
    if(freeTime.back())throw runtime_error("Final POINT time must be numeric or TOTAL_TIME must be set");
    vector<int> anchors;
    for(int i=0;i<(int)knots.size();++i)if(!freeTime[i])anchors.push_back(i);
    for(size_t g=1;g<anchors.size();++g){
        int a=anchors[g-1],b=anchors[g];
        double span=knots[b]-knots[a];
        if(span<(b-a)*minSegmentTime-1e-12)throw runtime_error("Fixed time anchors leave insufficient room for MIN_SEGMENT_TIME");
        timeGroups.push_back({a,b,knots[a],knots[b]});
        for(int i=a+1;i<b;++i)knots[i]=knots[a]+span*(i-a)/double(b-a);
    }
    for(auto &b:timeBounds)if(b.index<0||b.index>=(int)knots.size()||b.lower>b.upper||b.weight<0)
        throw runtime_error("Invalid TIME_BOUND (index is zero-based)");
    for(size_t i=1;i<knots.size();i++)if(knots[i]<=knots[i-1])throw runtime_error("POINT times must strictly increase");
    if(openC2 && periodicC2)throw runtime_error("C2 open mode and PERIODIC C2 cannot both be enabled");
    if(openC2 && (!startC2.present || !endC2.present))throw runtime_error("C2 open mode requires ENDPOINT_C2 start/end");
    if(openC2 && points.size()!=4)throw runtime_error("Open cubic C2 requires exactly four POINT lines");
    if(openC2 && (!segmentDerivativeBounds.empty() || !segmentDerivativeTargets.empty() || !segmentPositionBounds.empty()))throw runtime_error("Open cubic C2: segment-indexed constraints are not supported with implicit support knots; use absolute-time constraints");
    if(periodicC2){
        if(points.size()<3)throw runtime_error("PERIODIC C2 needs at least 3 POINT lines (including closing point)");
        const int last=int(points.size())-1;
        for(int axis=0;axis<2;axis++){
            bool aFree=axis==0?freeX[0]:freeY[0],bFree=axis==0?freeX[last]:freeY[last];
            double a=axis==0?points[0].x:points[0].y;
            double b=axis==0?points[last].x:points[last].y;
            if(!aFree&&!bFree && abs(a-b)>1e-10)
                throw runtime_error("PERIODIC C2: first and last POINT fixed coordinates must match");
            // One fixed endpoint fixes both. Two free endpoints share one variable.
            if(!aFree || !bFree){
                double value=aFree?b:a;
                if(axis==0){points[0].x=points[last].x=value;freeX[0]=freeX[last]=false;}
                else {points[0].y=points[last].y=value;freeY[0]=freeY[last]=false;}
            }
        }
    }
    if(flatStanceSegment>=0){
        if(!periodicC2)throw runtime_error("FLAT_STANCE requires PERIODIC C2");
        if(flatStanceSegment!=int(points.size())-2)
            throw runtime_error("This version supports FLAT_STANCE only on the final segment (stance closes the loop)");
        if(freeY[0] || freeY[flatStanceSegment] || freeY.back())
            throw runtime_error("FLAT_STANCE needs fixed start and stance-start Y coordinates");
        if(abs(points[0].y-flatStanceHeight)>1e-10 || abs(points[flatStanceSegment].y-flatStanceHeight)>1e-10)
            throw runtime_error("FLAT_STANCE endpoints must have the specified fixed Y height");
        if(allowInteriorPointMovement)
            throw runtime_error("FLAT_STANCE does not support MOVE_POINTS true");
    }
    if(leg.enabled){
        if(leg.l1<=0||leg.l2<=0||leg.m1<0||leg.m2<0||leg.mp<0||leg.I1<0||leg.I2<0||leg.lc1<0||leg.lc1>leg.l1||leg.lc2<0||leg.lc2>leg.l2||leg.efficiency<=0||leg.efficiency>1||leg.energyWeight<0||leg.limitWeight<0||leg.singularityWeight<0)
            throw runtime_error("Invalid LEG parameters: require positive link lengths, legal COM, nonnegative inertia/masses, 0<efficiency<=1");
        if(leg.q1min>leg.q1max||leg.q2min>leg.q2max||leg.torqueLimit<=0||leg.speedLimit<=0)
            throw runtime_error("Invalid JOINT_LIMITS or MOTOR_LIMITS");
    }
    if(samplesPerSegment<2 || optimizerSteps<0)throw runtime_error("Invalid sampling or optimizer step setting");
    auto inDomain=[&](double u){return u>=knots.front()&&u<=knots.back();};
    for(auto &t:tangentTargets)if(!inDomain(t.u))throw runtime_error("TANGENT outside parameter range");
    for(auto &t:curvatureTargets)if(!inDomain(t.u))throw runtime_error("CURVATURE outside parameter range");
    for(auto &t:derivativeBounds){
        if(t.from>t.to||!inDomain(t.from)||!inDomain(t.to)||t.lower>t.upper||t.weight<0)throw runtime_error("Invalid DERIVATIVE interval/bounds/weight");
    }
    for(const auto& b:segmentDerivativeBounds)
        if(b.index<0||b.index>=int(points.size())-1||b.lower>b.upper||b.weight<0)
            throw runtime_error("Invalid SEGMENT_DERIVATIVE_BOUND (index must be 0..POINT_COUNT-2; lower <= upper; weight >= 0)");
    for(const auto& b:segmentDerivativeTargets)
        if(b.index<0||b.index>=int(points.size())-1||b.weight<0)
            throw runtime_error("Invalid SEGMENT_DERIVATIVE_TARGET (index must be 0..POINT_COUNT-2; weight >= 0)");
    for(auto &t:positionBounds)if(!inDomain(t.u)||t.lower>t.upper||t.weight<0)throw runtime_error("Invalid POSITION_BOUND");
    for(const auto& b:positionIntervalBounds)
        if(b.from>b.to||!inDomain(b.from)||!inDomain(b.to)||b.lower>b.upper||b.weight<0)
            throw runtime_error("Invalid POSITION_INTERVAL_BOUND interval/bounds/weight");
    for(const auto& b:segmentPositionBounds)
        if(b.index<0||b.index>=int(points.size())-1||b.lower>b.upper||b.weight<0)
            throw runtime_error("Invalid SEGMENT_POSITION_BOUND (index must be 0..POINT_COUNT-2; lower <= upper; weight >= 0)");
    for(const auto& b:waypointBounds){
        if(b.index<0||b.index>=int(points.size())||b.lower>b.upper||b.weight<0)
            throw runtime_error("Invalid WAYPOINT_BOUND (zero-based index, ordered bounds, nonnegative weight)");
        bool fixed=b.component=='x'?!freeX[b.index]:!freeY[b.index];
        if(fixed&&!allowInteriorPointMovement){
            double value=b.component=='x'?points[b.index].x:points[b.index].y;
            if(value<b.lower-1e-10||value>b.upper+1e-10)
                throw runtime_error("WAYPOINT_BOUND incompatible with fixed POINT coordinate at index "+to_string(b.index));
        }
    }
    // Hard waypoint bounds are intersected per independent coordinate.
    // For periodic curves the closing waypoint is an alias of waypoint 0.
    // Reject conflicting hard ranges before any optimization.
    for(size_t i=0;i<points.size();++i)for(char axis : {'x','y'}){
        int representative = (periodicC2 && i+1==points.size()) ? 0 : int(i);
        if(representative!=int(i))continue;
        double lo=-1e100,hi=1e100;
        for(const auto& b:waypointBounds)if(b.hard && b.component==axis &&
            (b.index==representative || (periodicC2 && representative==0 && b.index==int(points.size())-1))){
            lo=max(lo,b.lower);hi=min(hi,b.upper);
        }
        if(lo>hi)throw runtime_error("Conflicting HARD WAYPOINT_BOUND constraints on point "+to_string(i)+" axis "+axis);
        bool movable=(axis=='x'?freeX[i]:freeY[i]) || (allowInteriorPointMovement && i>0 && i+1<points.size());
        if(!movable){
            double v=axis=='x'?points[i].x:points[i].y;
            if(v<lo-1e-10 || v>hi+1e-10)
                throw runtime_error("HARD WAYPOINT_BOUND incompatible with fixed POINT coordinate at index "+to_string(i));
        }
    }
    for(auto &t:aboveConstraints)if(t.from>t.to||!inDomain(t.from)||!inDomain(t.to)||t.weight<0)throw runtime_error("Invalid ABOVE interval or weight");
    for(auto &t:averageSpeedConstraints)if(t.from>=t.to||!inDomain(t.from)||!inDomain(t.to)||t.lower<0||t.lower>t.upper||t.weight<0)throw runtime_error("Invalid AVERAGE_SPEED interval/bounds/weight");
    for(auto &t:averageVelocityConstraints)if(t.from>=t.to||!inDomain(t.from)||!inDomain(t.to)||t.lower>t.upper||t.weight<0)throw runtime_error("Invalid AVERAGE_VELOCITY interval/bounds/weight");
}

struct Curve {
    vector<Vec> p,m;
    vector<double> u;
    bool quintic=false;
    vector<array<Vec,6>> qcoef; // coefficients in local normalized segment time z
    int findSeg(double t) const {
        if(t<=u.front()) return 0;
        if(t>=u.back()) return int(u.size())-2;
        return int(upper_bound(u.begin(),u.end(),t)-u.begin())-1;
    }
    // Evaluate with derivatives with respect to u (NOT local segment t).
    void eval(double t,Vec &pos,Vec &d1,Vec &d2) const {
        int i=findSeg(t); double h=u[i+1]-u[i];
        double z=clamp((t-u[i])/h,0.0,1.0), z2=z*z,z3=z2*z;
        if(quintic){
            const auto &a=qcoef.at(i);
            pos=((((a[5]*z+a[4])*z+a[3])*z+a[2])*z+a[1])*z+a[0];
            d1=(((a[5]*(5*z)+a[4]*4)*z+a[3]*3)*z+a[2]*2)*z+a[1];
            d1=d1/h;
            d2=((a[5]*(20*z)+a[4]*12)*z+a[3]*6)*z+a[2]*2;
            d2=d2/(h*h);
            return;
        }
        // Hermite basis
        pos=p[i]*(2*z3-3*z2+1)+m[i]*(h*(z3-2*z2+z))
           +p[i+1]*(-2*z3+3*z2)+m[i+1]*(h*(z3-z2));
        d1=(p[i]*(6*z2-6*z)+m[i]*(h*(3*z2-4*z+1))
           +p[i+1]*(-6*z2+6*z)+m[i+1]*(h*(3*z2-2*z)))/h;
        d2=(p[i]*(12*z-6)+m[i]*(h*(6*z-4))
           +p[i+1]*(-12*z+6)+m[i+1]*(h*(6*z-2)))/(h*h);
    }
};

// Solve for interior node tangent vectors from C2 continuity.
// With secants d_i=(P_{i+1}-P_i)/h_i, the equations are:
// h_i*m_{i-1} + 2(h_{i-1}+h_i)*m_i + h_{i-1}*m_{i+1}
//       = 3(h_i*d_{i-1} + h_{i-1}*d_i).
Curve buildCurve(const vector<Vec>& p,const vector<double>& times,Vec left,Vec right){
    int n=int(p.size())-1;
    Curve c; c.p=p;c.u=times;c.m.assign(n+1,{});c.m[0]=left;c.m[n]=right;
    if(n==1) return c;
    int count=n-1;vector<double> a(count),b(count),cc(count);
    vector<Vec> rhs(count);
    for(int i=1;i<n;i++){
        double hm=times[i]-times[i-1],hp=times[i+1]-times[i];
        Vec dm=(p[i]-p[i-1])/hm,dp=(p[i+1]-p[i])/hp;
        int j=i-1;
        a[j]=hp;b[j]=2*(hm+hp);cc[j]=hm;
        rhs[j]=(dm*hp+dp*hm)*3.0;
    }
    rhs[0]=rhs[0]-left*a[0];a[0]=0;
    rhs[count-1]=rhs[count-1]-right*cc[count-1];cc[count-1]=0;
    for(int j=1;j<count;j++){
        double factor=a[j]/b[j-1];
        b[j]-=factor*cc[j-1];rhs[j]=rhs[j]-rhs[j-1]*factor;
    }
    c.m[n-1]=rhs[count-1]/b[count-1];
    for(int j=count-2;j>=0;j--)
        c.m[j+1]=(rhs[j]-c.m[j+2]*cc[j])/b[j];
    return c;
}

// Open, C2, EXACT cubic construction. Four user points are preserved.
// Two implicit cubic knots are inserted, one halfway into the first interval
// and one halfway into the final interval. Their X,Y positions are solved
// algebraically so BOTH endpoint accelerations match ENDPOINT_C2 exactly.
// This supplies the missing degrees of freedom without changing user POINTs.
static int openIndex(int i){ return i==0?0:(i==1?2:(i==2?3:5)); }
Curve buildOpenC2Curve(const vector<Vec>& userP,const vector<double>& userT){
    if(userP.size()!=4)throw runtime_error("Open cubic C2 currently requires exactly four POINT entries");
    vector<double> t={userT[0],(userT[0]+userT[1])/2,userT[1],userT[2],(userT[2]+userT[3])/2,userT[3]};
    vector<Vec> p={userP[0],(userP[0]+userP[1])*0.5,userP[1],userP[2],(userP[2]+userP[3])*0.5,userP[3]};
    auto residual=[&](const vector<Vec>& q)->pair<Vec,Vec>{
        Curve c=buildCurve(q,t,startC2.velocity,endC2.velocity);
        Vec z,v,as,ae;
        c.eval(t.front(),z,v,as);c.eval(t.back(),z,v,ae);
        return {as-startC2.acceleration,ae-endC2.acceleration};
    };
    auto base=residual(p);
    auto one=p;one[1].x+=1.0;auto r1=residual(one);
    one=p;one[4].x+=1.0;auto r2=residual(one);
    double a=r1.first.x-base.first.x,b=r2.first.x-base.first.x;
    double c=r1.second.x-base.second.x,d=r2.second.x-base.second.x;
    double determinant=a*d-b*c;
    if(abs(determinant)<1e-12)throw runtime_error("Open cubic C2 internal-knot system singular");
    auto solve=[&](double R0,double R1){return pair<double,double>{(-R0*d+b*R1)/determinant,(-a*R1+c*R0)/determinant};};
    auto dx=solve(base.first.x,base.second.x),dy=solve(base.first.y,base.second.y);
    p[1].x+=dx.first;p[4].x+=dx.second;
    p[1].y+=dy.first;p[4].y+=dy.second;
    return buildCurve(p,t,startC2.velocity,endC2.velocity);
}

// Exact periodic cubic spline derivatives. There are N distinct knots and N
// segments: the final (N+1)th point is identical to the first one.
// Enforce first derivatives m[N]=m[0] and C2 at ALL joints including wrap.
// Solve a cyclic tridiagonal system by dense Gaussian elimination with pivoting.
Curve buildPeriodicCurve(const vector<Vec>& p,const vector<double>& times){
    const int n=int(p.size())-1;
    Curve c;c.p=p;c.u=times;c.m.assign(n+1,{});
    vector<vector<double>> A(n,vector<double>(n,0.0));
    vector<Vec> rhs(n);
    for(int i=0;i<n;i++){
        int prev=(i+n-1)%n,next=(i+1)%n;
        double hm=times[prev+1]-times[prev],hp=times[i+1]-times[i];
        Vec dm=(p[prev+1]-p[prev])/hm,dp=(p[i+1]-p[i])/hp;
        A[i][prev]+=hp;
        A[i][i]+=2*(hm+hp);
        A[i][next]+=hm;
        rhs[i]=(dm*hp+dp*hm)*3.0;
    }
    for(int i=0;i<n;i++){
        int pivot=i;
        for(int k=i+1;k<n;k++)if(abs(A[k][i])>abs(A[pivot][i]))pivot=k;
        if(abs(A[pivot][i])<1e-14)throw runtime_error("Singular periodic spline system");
        swap(A[i],A[pivot]);swap(rhs[i],rhs[pivot]);
        for(int k=i+1;k<n;k++){
            double factor=A[k][i]/A[i][i];
            for(int j=i;j<n;j++)A[k][j]-=factor*A[i][j];
            rhs[k]=rhs[k]-rhs[i]*factor;
        }
    }
    for(int i=n-1;i>=0;i--){
        Vec v=rhs[i];
        for(int j=i+1;j<n;j++)v=v-c.m[j]*A[i][j];
        c.m[i]=v/A[i][i];
    }
    c.m[n]=c.m[0];
    return c;
}

// Eight-point Gauss-Legendre quadrature, split at knot boundaries.
// Integrates true geometric arc length, not just waypoint chord distances.
double arcLength(const Curve& c,double from,double to){
    static const double nodes[]={0.1834346424956498,0.5255324099163290,0.7966664774136267,0.9602898564975363};
    static const double weights[]={0.3626837833783620,0.3137066458778873,0.2223810344533745,0.1012285362903763};
    double total=0.0;
    for(size_t i=0;i+1<c.u.size();i++){
        double a=max(from,c.u[i]), b=min(to,c.u[i+1]);
        if(b<=a)continue;
        double mid=0.5*(a+b),half=0.5*(b-a);
        for(int j=0;j<4;j++)for(double sign:{-1.0,1.0}){
            Vec p,v,acc;c.eval(mid+sign*half*nodes[j],p,v,acc);
            total+=half*weights[j]*sqrt(norm2(v));
        }
    }
    return total;
}
double meanVelocity(const Curve& c,double from,double to,char axis){
    Vec a,va,aa,b,vb,ab;c.eval(from,a,va,aa);c.eval(to,b,vb,ab);
    return (axis=='x'?b.x-a.x:b.y-a.y)/(to-from);
}
double boundError(double value,double lo,double hi){
    return max(0.0,lo-value)+max(0.0,value-hi);
}
double positivePart(double x){return max(0.0,x);}
double sq(double x){return x*x;}
double curvature(Vec d1,Vec d2){
    double q=norm2(d1);return q>1e-8?cross(d1,d2)/pow(q,1.5):numeric_limits<double>::quiet_NaN();
}

// Initial guess for free coordinates: interpolate between nearest fixed
// coordinates. For coordinates with no fixed anchors, default to zero.
double initialCoordinate(size_t index, bool xAxis) {
    const auto &freeCoord = xAxis?freeX:freeY;
    auto val=[&](size_t i){return xAxis?points[i].x:points[i].y;};
    if(!freeCoord[index])return val(index);
    int left=int(index)-1,right=int(index)+1;
    while(left>=0 && freeCoord[left])--left;
    while(right<int(points.size()) && freeCoord[right])++right;
    if(left>=0 && right<int(points.size())) {
        double z=(knots[index]-knots[left])/(knots[right]-knots[left]);
        return val(left)*(1-z)+val(right)*z;
    }
    if(left>=0)return val(left);
    if(right<int(points.size()))return val(right);
    return 0.0;
}

vector<double> initialParameters(){
    vector<Vec> p=points;
    for(size_t i=0;i<p.size();++i){
        if(freeX[i])p[i].x=initialCoordinate(i,true);
        if(freeY[i])p[i].y=initialCoordinate(i,false);
    }
    Vec a=(p[1]-p[0])/(knots[1]-knots[0]);
    Vec b=(p.back()-p[p.size()-2])/(knots.back()-knots[knots.size()-2]);
    vector<double> z=(periodicC2||openC2)?vector<double>{}:vector<double>{a.x,a.y,b.x,b.y};
    for(size_t i=0;i<p.size();++i){
        if(periodicC2 && i+1==p.size())continue; // alias last point to first
        if(freeX[i] || (allowInteriorPointMovement&&i>0&&i+1<p.size()))z.push_back(p[i].x);
        if(freeY[i] || (allowInteriorPointMovement&&i>0&&i+1<p.size()))z.push_back(p[i].y);
    }
    // One unconstrained log-duration per segment in every group with a free interior time.
    // Softmax enforces exact anchored times, strict order, and minimum durations.
    for(const auto& g:timeGroups)if(g.last-g.first>1)
        for(int i=g.first;i<g.last;++i)z.push_back(0.0);
    return z;
}

// Project optimization variables onto the intersection of HARD waypoint bounds.
// Unlike penalty weights this gives exact feasible waypoint coordinates (up to
// floating point precision) at EVERY objective evaluation. It does not enforce
// any other soft bounds, IK reachability, or continuous path clearance.
void projectHardWaypointBounds(vector<double>& z){
    size_t j=(periodicC2||openC2)?0:4;
    for(size_t i=0;i<points.size();++i){
        if(periodicC2 && i+1==points.size())continue;
        for(char axis : {'x','y'}){
            bool movable=(axis=='x'?freeX[i]:freeY[i]) ||
                (allowInteriorPointMovement && i>0 && i+1<points.size());
            if(!movable)continue;
            double lo=-1e100, hi=1e100;
            for(const auto& b:waypointBounds){
                if(!b.hard || b.component!=axis)continue;
                if(b.index!=int(i) && !(periodicC2 && i==0 && b.index==int(points.size())-1))continue;
                lo=max(lo,b.lower);hi=min(hi,b.upper);
            }
            z.at(j)=max(lo,min(hi,z.at(j)));
            ++j;
        }
    }
}

vector<double> timesFromParameters(const vector<double>& z,size_t offset){
    vector<double> times=knots;
    for(const auto& g:timeGroups){
        const int n=g.last-g.first;
        if(n<=1)continue;
        double maxLog=-1e100;
        for(int j=0;j<n;++j)maxLog=max(maxLog,z.at(offset+j));
        vector<double> weights(n);double sum=0;
        for(int j=0;j<n;++j){weights[j]=exp(z.at(offset+j)-maxLog);sum+=weights[j];}
        double remaining=g.end-g.start-n*minSegmentTime;
        times[g.first]=g.start;
        for(int j=0;j<n;++j)times[g.first+j+1]=times[g.first+j]+minSegmentTime+remaining*weights[j]/sum;
        times[g.last]=g.end;
        offset+=n;
    }
    return times;
}

// Exact flat final segment in a PERIODIC C2 CUBIC spline.
// A cubic with equal endpoint heights is constant iff the endpoint slopes are
// zero. Those slopes are linear functions of free waypoint Y values, even when
// segment TIMES vary. Project free Y waypoints into the affine equality space
// intersected with the HARD waypoint boxes. For up to 8 free Y points, enumerate
// possible active faces and solve the 2-equality Euclidean projection exactly.
// Other axes and the swing remain cubic and C2, not quintic.
static bool solveFlatLinear(double a00,double a01,double a10,double a11,
                            double b0,double b1,double& x0,double& x1){
    double det=a00*a11-a01*a10;
    if(abs(det)<1e-19)return false;
    x0=(b0*a11-a01*b1)/det;x1=(a00*b1-b0*a10)/det;
    return true;
}
void enforceFlatLastSegment(vector<Vec>& p,const vector<double>& times){
    if(flatStanceSegment<0)return;
    const int seg=flatStanceSegment;
    vector<int> vars;
    vector<double> lo,hi,des;
    for(int i=1;i<seg;++i)if(freeY[i]){
        vars.push_back(i);des.push_back(p[i].y);
        double l=-1e100,h=1e100;
        for(const auto& b:waypointBounds)if(b.hard && b.index==i && b.component=='y'){
            l=max(l,b.lower);h=min(h,b.upper);
        }
        lo.push_back(l);hi.push_back(h);
    }
    int m=int(vars.size());
    if(m<2)throw runtime_error("FLAT_STANCE needs at least 2 free swing Y coordinates");
    if(m>8)throw runtime_error("FLAT_STANCE currently supports up to 8 free swing Y coordinates");
    // Coefficients for the two stance-end velocities, using the existing
    // periodic cubic C2 construction (no finite-difference approximation).
    vector<Vec> base=p;
    for(int idx:vars)base[idx].y=0.0;
    base.back()=base.front();
    auto cb=buildPeriodicCurve(base,times);
    double rhs0=-cb.m[0].y,rhs1=-cb.m[seg].y;
    vector<double> a(m),b(m);
    for(int k=0;k<m;++k){
        auto q=base;q[vars[k]].y=1.0;
        auto c=buildPeriodicCurve(q,times);
        a[k]=c.m[0].y-cb.m[0].y;
        b[k]=c.m[seg].y-cb.m[seg].y;
    }
    double best=1e300;
    vector<double> bestX;
    int patterns=1;for(int i=0;i<m;++i)patterns*=3;
    // Each component is free, pinned to lower, or pinned to upper bound.
    for(int pat=0;pat<patterns;++pat){
        int code=pat;
        vector<double> x(m,0.0);vector<int> freeSet;
        double r0=rhs0,r1=rhs1;
        bool legal=true;
        for(int k=0;k<m;++k){
            int state=code%3;code/=3;
            if(state==0)freeSet.push_back(k);
            else if(state==1){if(lo[k]<-1e50){legal=false;break;}x[k]=lo[k];r0-=a[k]*x[k];r1-=b[k]*x[k];}
            else {if(hi[k]>1e50){legal=false;break;}x[k]=hi[k];r0-=a[k]*x[k];r1-=b[k]*x[k];}
        }
        if(!legal)continue;
        double aa=0,ab=0,bb=0,ga=-r0,gb=-r1;
        for(int k:freeSet){
            aa+=a[k]*a[k];ab+=a[k]*b[k];bb+=b[k]*b[k];
            ga+=a[k]*des[k];gb+=b[k]*des[k];
        }
        double l0=0,l1=0;
        if(!solveFlatLinear(aa,ab,ab,bb,ga,gb,l0,l1))continue;
        for(int k:freeSet)x[k]=des[k]-a[k]*l0-b[k]*l1;
        for(int k=0;k<m;++k)if(x[k]<lo[k]-1e-9 || x[k]>hi[k]+1e-9){legal=false;break;}
        if(!legal)continue;
        double err0=-rhs0,err1=-rhs1,dist=0;
        for(int k=0;k<m;++k){err0+=a[k]*x[k];err1+=b[k]*x[k];dist+=pow(x[k]-des[k],2);}
        if(abs(err0)>1e-7 || abs(err1)>1e-7)continue;
        if(dist<best){best=dist;bestX=x;}
    }
    if(bestX.empty()){
        // The supplied waypoint height boxes and times are incompatible with
        // exact C2 flatness; reject the candidate rather than pretend it works.
        throw runtime_error("FLAT_STANCE infeasible for these waypoint times and HARD Y bounds");
    }
    for(int k=0;k<m;++k)p[vars[k]].y=bestX[k];
}

Curve curveFromParameters(const vector<double>& z){
    auto p=points;
    size_t j=(periodicC2||openC2)?0:4;
    for(size_t i=0;i<p.size();++i){
        if(periodicC2 && i+1==p.size())continue;
        if(freeX[i] || (allowInteriorPointMovement&&i>0&&i+1<p.size()))p[i].x=z.at(j++);
        if(freeY[i] || (allowInteriorPointMovement&&i>0&&i+1<p.size()))p[i].y=z.at(j++);
    }
    vector<double> times=timesFromParameters(z,j);
    if(periodicC2){p.back()=p.front();enforceFlatLastSegment(p,times);return buildPeriodicCurve(p,times);}
    if(openC2)return buildOpenC2Curve(p,times);
    return buildCurve(p,times,{z[0],z[1]},{z[2],z[3]});
}

// Standard two-link planar rigid manipulator inverse dynamics with a point payload
// at the ankle. No gearbox, rotor inertia, hip motion or hybrid contacts modeled.
// Joint angular velocities are obtained by inverse Jacobian; finite energies are
// reported only for workspace-reachable, non-singular foot samples.
struct MotorState {
    double q1=0,q2=0,w1=0,w2=0,a1=0,a2=0,tau1=0,tau2=0,p1=0,p2=0;
    double penalty=0;bool valid=false;
};
MotorState motorState(Vec p,Vec v,Vec acc){
    MotorState s;
    double x=p.x-leg.hipX,y=p.y-leg.hipY,L1=leg.l1,L2=leg.l2;
    double c2=(x*x+y*y-L1*L1-L2*L2)/(2*L1*L2);
    if(abs(c2)>=1.0-1e-6){
        double overflow=max(0.0,abs(c2)-(1.0-1e-4));
        s.penalty=leg.singularityWeight*(1.0+1e4*overflow*overflow);
        return s;
    }
    double sn2=leg.elbow*sqrt(max(0.0,1-c2*c2));
    s.q2=atan2(sn2,c2);
    s.q1=atan2(y,x)-atan2(L2*sn2,L1+L2*c2);
    double q12=s.q1+s.q2;
    double J11=-L1*sin(s.q1)-L2*sin(q12),J12=-L2*sin(q12);
    double J21=L1*cos(s.q1)+L2*cos(q12),J22=L2*cos(q12);
    double det=J11*J22-J12*J21;
    if(abs(det)<1e-9){s.penalty=leg.singularityWeight*1e3;return s;}
    auto inv=[&](Vec rhs){return Vec{(J22*rhs.x-J12*rhs.y)/det,(-J21*rhs.x+J11*rhs.y)/det};};
    Vec w=inv(v);s.w1=w.x;s.w2=w.y;
    double w12=s.w1+s.w2;
    Vec jdotW={-L1*cos(s.q1)*s.w1*s.w1-L2*cos(q12)*w12*w12,
               -L1*sin(s.q1)*s.w1*s.w1-L2*sin(q12)*w12*w12};
    Vec a=inv(acc-jdotW);s.a1=a.x;s.a2=a.y;
    double m1=leg.m1,m2=leg.m2,mp=leg.mp,lc1=leg.lc1,lc2=leg.lc2;
    double b=m2*L1*lc2+mp*L1*L2;
    double M11=leg.I1+leg.I2+m1*lc1*lc1+m2*(L1*L1+lc2*lc2+2*L1*lc2*c2)+mp*(L1*L1+L2*L2+2*L1*L2*c2);
    double M12=leg.I2+m2*(lc2*lc2+L1*lc2*c2)+mp*(L2*L2+L1*L2*c2);
    double M22=leg.I2+m2*lc2*lc2+mp*L2*L2;
    double h=b*sn2;
    double G1=leg.g*((m1*lc1+(m2+mp)*L1)*cos(s.q1)+(m2*lc2+mp*L2)*cos(q12));
    double G2=leg.g*(m2*lc2+mp*L2)*cos(q12);
    // Constant EXTERNAL force acting ON the foot; actuator must oppose it.
    s.tau1=M11*s.a1+M12*s.a2-h*(2*s.w1*s.w2+s.w2*s.w2)+G1-(J11*leg.forceX+J21*leg.forceY);
    s.tau2=M12*s.a1+M22*s.a2+h*s.w1*s.w1+G2-(J12*leg.forceX+J22*leg.forceY);
    s.p1=s.tau1*s.w1;s.p2=s.tau2*s.w2;
    s.penalty=leg.limitWeight*(sq(boundError(s.q1,leg.q1min,leg.q1max))+
           sq(boundError(s.q2,leg.q2min,leg.q2max))+
           sq(positivePart(abs(s.w1)-leg.speedLimit))+sq(positivePart(abs(s.w2)-leg.speedLimit))+
           sq(positivePart(abs(s.tau1)-leg.torqueLimit))+sq(positivePart(abs(s.tau2)-leg.torqueLimit)));
    s.valid=true;return s;
}
double electricalMechanicalCost(double power){
    if(leg.mode=="absolute")return abs(power)/leg.efficiency;
    return max(0.0,power)/leg.efficiency;
}
struct EnergyStats {double energy=0,positive=0,negative=0,signedWork=0,peakAbs=0,penalty=0;int invalid=0;};
EnergyStats evaluateEnergy(const Curve& c,int subdivisions=0){
    EnergyStats stats;int n=max(2,subdivisions>0?subdivisions:samplesPerSegment);
    for(size_t i=0;i+1<c.u.size();++i){
        double h=c.u[i+1]-c.u[i],dt=h/n;
        for(int j=0;j<n;++j){
            double u=c.u[i]+(j+0.5)*dt;
            Vec p,v,a;c.eval(u,p,v,a);
            MotorState s=motorState(p,v,a);
            if(!s.valid){stats.invalid++;stats.penalty+=dt*s.penalty;continue;}
            double e1=electricalMechanicalCost(s.p1),e2=electricalMechanicalCost(s.p2);
            stats.energy+=dt*(e1+e2);
            stats.positive+=dt*(max(0.0,s.p1)+max(0.0,s.p2));
            stats.negative+=dt*(max(0.0,-s.p1)+max(0.0,-s.p2));
            stats.signedWork+=dt*(s.p1+s.p2);
            stats.peakAbs=max({stats.peakAbs,abs(s.p1),abs(s.p2)});
            stats.penalty+=dt*s.penalty;
        }
    }
    return stats;
}

// Exact coordinate range of a cubic Hermite segment over a clipped subinterval.
// Derivative is quadratic, so extrema occur only at the interval boundaries
// or at real roots of the derivative inside it. No grid sampling is required.
pair<double,double> coordinateRangeOnSegment(const Curve& c,int i,char axis,double from,double to){
    double t0=c.u[i],h=c.u[i+1]-c.u[i];
    double s0=max(0.0,min(1.0,(from-t0)/h));
    double s1=max(0.0,min(1.0,(to-t0)/h));
    if(s1<s0)swap(s0,s1);
    auto get=[&](Vec p){return axis=='x'?p.x:p.y;};
    if(c.quintic){
        const auto &a=c.qcoef[i];
        auto val=[&](double z){return get(((((a[5]*z+a[4])*z+a[3])*z+a[2])*z+a[1])*z+a[0]);};
        auto der=[&](double z){return get((((a[5]*(5*z)+a[4]*4)*z+a[3]*3)*z+a[2]*2)*z+a[1]);};
        double lo=min(val(s0),val(s1)),hi=max(val(s0),val(s1));
        const int N=128;
        double previous=s0,dp=der(previous);
        for(int k=1;k<=N;k++){
            double z=s0+(s1-s0)*k/N,d=der(z);
            if(dp*d<=0){double L=previous,R=z,dl=dp;
                for(int it=0;it<50;it++){double M=(L+R)*0.5,dm=der(M);if(dl*dm<=0)R=M;else {L=M;dl=dm;}}
                double v=val((L+R)*0.5);lo=min(lo,v);hi=max(hi,v);
            }
            previous=z;dp=d;
        }
        return {lo,hi};
    }
    double p0=get(c.p[i]),p1=get(c.p[i+1]),m0=get(c.m[i]),m1=get(c.m[i+1]);
    double a=2*p0-2*p1+h*(m0+m1);
    double b=-3*p0+3*p1-h*(2*m0+m1);
    double cc=h*m0,d=p0;
    auto evaluate=[&](double s){return ((a*s+b)*s+cc)*s+d;};
    double lo=min(evaluate(s0),evaluate(s1)),hi=max(evaluate(s0),evaluate(s1));
    auto add=[&](double s){if(s>s0&&s<s1){double v=evaluate(s);lo=min(lo,v);hi=max(hi,v);}};
    if(abs(a)>1e-14){
        double disc=4*b*b-12*a*cc;
        if(disc>=0){double root=sqrt(disc);add((-2*b+root)/(6*a));add((-2*b-root)/(6*a));}
    }else if(abs(b)>1e-14){add(-cc/(2*b));}
    return {lo,hi};
}
// All-time coordinate extrema within [from,to], split at the current
// optimized knots. Handles free waypoint times and zero-width intervals.
pair<double,double> coordinateRangeOnInterval(const Curve& c,char axis,double from,double to){
    double lo=1e100,hi=-1e100;
    for(int i=0;i+1<int(c.u.size());++i){
        double a=max(from,c.u[i]),b=min(to,c.u[i+1]);
        if(b<a-1e-12)continue;
        auto r=coordinateRangeOnSegment(c,i,axis,a,b);
        lo=min(lo,r.first);hi=max(hi,r.second);
    }
    if(lo>hi)throw runtime_error("Position interval does not overlap curve domain");
    return {lo,hi};
}
double rangeViolation(pair<double,double> actual,double lower,double upper){
    return max(positivePart(lower-actual.first),positivePart(actual.second-upper));
}

struct Diagnostics {double energy=0,legPenalty=0,tangent=0,curvature=0,derivative=0,segmentDerivative=0,above=0,position=0,waypoint=0,positionInterval=0,segmentPosition=0,anchor=0,jerk=0,averageSpeed=0,averageVelocity=0,time=0;};
double objective(const vector<double>& z,Diagnostics* out=nullptr){
    Curve c;Diagnostics d;
    try {c=curveFromParameters(z);}
    catch(const runtime_error& e){
        if(flatStanceSegment>=0){if(out)*out=d;return 1e15;}
        throw;
    }
    if(leg.enabled){
        EnergyStats e=evaluateEnergy(c);
        d.energy=leg.energyWeight*e.energy;
        d.legPenalty=e.penalty;
    }
    if(jerkWeight>0)for(size_t i=0;i+1<c.u.size();++i){
        double h=c.u[i+1]-c.u[i];
        // Cubic Hermite third derivative is constant within each segment.
        Vec j=(c.p[i]*12.0 + c.p[i+1]*(-12.0)
               + (c.m[i]+c.m[i+1])*(6.0*h))/(h*h*h);
        if(c.quintic){
            const auto &a=c.qcoef[i];double acc=0;
            for(int k=0;k<8;k++){double z=(k+0.5)/8.0;
                Vec v=((a[5]*(60*z)+a[4]*24)*z+a[3]*6)/(h*h*h);
                acc+=norm2(v);
            }
            d.jerk+=jerkWeight*h*acc/8.0;
        }else d.jerk+=jerkWeight*h*norm2(j);
    }
    for(size_t i=1;i+1<points.size();i++)if(allowInteriorPointMovement){
        if(!freeX[i])d.anchor+=anchorWeight*sq(c.p[openC2?openIndex(int(i)):int(i)].x-points[i].x);
        if(!freeY[i])d.anchor+=anchorWeight*sq(c.p[openC2?openIndex(int(i)):int(i)].y-points[i].y);
    }
    for(const auto& b:positionBounds){
        Vec p,v,a;c.eval(b.u,p,v,a);
        double val=b.component=='x'?p.x:p.y;
        d.position+=b.weight*(sq(positivePart(b.lower-val))+sq(positivePart(val-b.upper)));
    }
    for(const auto& b:waypointBounds){
        if(b.hard)continue; // exactly enforced by projected optimization variables
        const Vec& p=c.p.at(openC2?openIndex(b.index):b.index);
        double val=b.component=='x'?p.x:p.y;
        d.waypoint+=b.weight*(sq(positivePart(b.lower-val))+sq(positivePart(val-b.upper)));
    }
    for(const auto& b:positionIntervalBounds){
        auto r=coordinateRangeOnInterval(c,b.component,b.from,b.to);
        d.positionInterval+=b.weight*(sq(positivePart(b.lower-r.first))+sq(positivePart(r.second-b.upper)));
    }
    for(const auto& b:segmentPositionBounds){
        auto r=coordinateRangeOnSegment(c,b.index,b.component,c.u[b.index],c.u[b.index+1]);
        d.segmentPosition+=b.weight*(sq(positivePart(b.lower-r.first))+sq(positivePart(r.second-b.upper)));
    }
    for(auto &target:tangentTargets){
        Vec p,v,a;c.eval(target.u,p,v,a);
        d.tangent+=target.weightX*sq(v.x-target.v.x)+target.weightY*sq(v.y-target.v.y);
    }
    for(auto &target:curvatureTargets){
        Vec p,v,a;c.eval(target.u,p,v,a);
        double speed2=norm2(v);
        if(speed2<1e-8)d.curvature+=1e4;
        else d.curvature+=target.weight*sq(curvature(v,a)-target.kappa);
    }
    int totalSegments=int(c.u.size())-1;
    for(int i=0;i<totalSegments;i++){
        double h=c.u[i+1]-c.u[i];
        for(int k=0;k<=samplesPerSegment;k++){
            double u=c.u[i]+h*k/samplesPerSegment;
            Vec p,v,a;c.eval(u,p,v,a);
            for(auto &bound:derivativeBounds){
                if(u+1e-10<bound.from||u-1e-10>bound.to)continue;
                double value=bound.component=='x'?v.x:v.y;
                d.derivative+=bound.weight*(sq(positivePart(bound.lower-value))
                                              +sq(positivePart(value-bound.upper)));
            }
            // These follow segment indices, not absolute time, so free waypoint times are safe.
            for(const auto& bound:segmentDerivativeBounds){
                if(bound.index!=i)continue;
                double value=bound.component=='x'?v.x:v.y;
                d.segmentDerivative+=bound.weight*(sq(positivePart(bound.lower-value))
                                      +sq(positivePart(value-bound.upper)));
            }
            for(const auto& target:segmentDerivativeTargets){
                if(target.index!=i)continue;
                double value=target.component=='x'?v.x:v.y;
                d.segmentDerivative+=target.weight*sq(value-target.target);
            }
            for(auto &bound:aboveConstraints){
                if(u+1e-10<bound.from||u-1e-10>bound.to)continue;
                d.above+=bound.weight*sq(positivePart(referenceY(p.x)+bound.margin-p.y));
            }
        }
    }
    for(const auto& b:timeBounds){
        double value=c.u.at(openC2?openIndex(b.index):b.index);
        d.time+=b.weight*sq(boundError(value,b.lower,b.upper));
    }
    for(const auto& b:averageSpeedConstraints){
        double value=arcLength(c,b.from,b.to)/(b.to-b.from);
        d.averageSpeed+=b.weight*sq(boundError(value,b.lower,b.upper));
    }
    for(const auto& b:averageVelocityConstraints){
        double value=meanVelocity(c,b.from,b.to,b.axis);
        d.averageVelocity+=b.weight*sq(boundError(value,b.lower,b.upper));
    }
    if(out)*out=d;
    return d.energy+d.legPenalty+d.tangent+d.curvature+d.derivative+d.segmentDerivative+d.above+d.position+d.waypoint+d.positionInterval+d.segmentPosition+d.anchor+d.jerk+d.averageSpeed+d.averageVelocity+d.time;
}

// Finite-difference gradient + backtracking gradient descent with adaptive
// scaling; no third-party optimization library required.
vector<double> optimize(vector<double> z){
    projectHardWaypointBounds(z);
    double f=objective(z);int noImprove=0;
    for(int iteration=0;iteration<optimizerSteps;iteration++){
        vector<double> g(z.size());
        for(size_t i=0;i<z.size();i++){
            double step=1e-5*max(1.0,abs(z[i]));
            auto zp=z,zm=z;
            zp[i]+=step;zm[i]-=step;
            projectHardWaypointBounds(zp);projectHardWaypointBounds(zm);
            double denom=zp[i]-zm[i];
            if(abs(denom)<1e-14){g[i]=0;continue;}
            g[i]=(objective(zp)-objective(zm))/denom;
            // If projected onto lower/upper bound, don't propose steps
            // pointing outside the feasible set. Other variables still move.
            if(abs(zp[i]-z[i])<1e-14 && g[i]<0)g[i]=0;
            if(abs(zm[i]-z[i])<1e-14 && g[i]>0)g[i]=0;
        }
        double gn=0;for(double v:g)gn+=v*v;
        if(gn<1e-16)break;
        double step=0.3,scale=max(1.0,sqrt(gn));bool success=false;
        for(int trial=0;trial<32;trial++){
            auto next=z;
            for(size_t i=0;i<z.size();i++)next[i]-=step*g[i]/scale;
            projectHardWaypointBounds(next);
            double fn=objective(next);
            if(fn<f-1e-12){z=move(next);f=fn;success=true;break;}
            step*=0.5;
        }
        if(!success){if(++noImprove>=5)break;}
        else noImprove=0;
        if(iteration%100==0)cerr<<"iteration "<<iteration<<", objective "<<f<<"\n";
    }
    return z;
}

void savePolynomialCSV(const Curve& c){
    ofstream out("polynomials_global_time.csv");
    out<<setprecision(16);
    out<<"segment,t_start,t_end,x0,x1,x2,x3,x4,x5,y0,y1,y2,y3,y4,y5\n";
    for(size_t i=0;i+1<c.u.size();i++){
        double h=c.u[i+1]-c.u[i], t0=c.u[i];
        array<Vec,6> a{};
        if(c.quintic)a=c.qcoef[i];
        else{
            a[0]=c.p[i];a[1]=c.m[i]*h;
            a[2]=(c.p[i+1]-c.p[i])*3-(c.m[i]*2+c.m[i+1])*h;
            a[3]=(c.p[i]-c.p[i+1])*2+(c.m[i]+c.m[i+1])*h;
        }
        array<Vec,6> b{};
        // P(t)=sum a[k]*((t-t0)/h)^k ; convert to global powers of t.
        for(int k=0;k<6;k++){
            double binom=1.0;
            for(int j=0;j<=k;j++){
                b[j]=b[j]+a[k]*(binom*pow(-t0,k-j)/pow(h,k));
                if(j<k)binom=binom*(k-j)/(j+1.0);
            }
        }
        out<<i<<","<<c.u[i]<<","<<c.u[i+1];
        for(auto v:b)out<<","<<v.x;
        for(auto v:b)out<<","<<v.y;
        out<<"\n";
    }
}

void saveMotorCSV(const Curve& c){
    if(!leg.enabled)return;
    ofstream o("motor_dynamics.csv");
    o<<"time,x,y,q_hip_rad,q_knee_rad,omega_hip_rad_s,omega_knee_rad_s,alpha_hip_rad_s2,alpha_knee_rad_s2,tau_hip_Nm,tau_knee_Nm,p_hip_W,p_knee_W,p_total_signed_W,p_total_positive_W,valid\n";
    o<<setprecision(12);
    for(size_t i=0;i+1<c.u.size();++i)for(int j=0;j<=samplesPerSegment;++j){
        double u=c.u[i]+(c.u[i+1]-c.u[i])*j/samplesPerSegment;
        Vec p,v,a;c.eval(u,p,v,a);MotorState s=motorState(p,v,a);
        o<<u<<","<<p.x<<","<<p.y<<","<<s.q1<<","<<s.q2<<","<<s.w1<<","<<s.w2<<","<<s.a1<<","<<s.a2<<","<<s.tau1<<","<<s.tau2<<","<<s.p1<<","<<s.p2<<","<<s.p1+s.p2<<","<<max(0.0,s.p1)+max(0.0,s.p2)<<","<<s.valid<<"\n";
    }
}
void saveCSV(const Curve& c){
    ofstream out("curve.csv"),cur("curvature.csv");
    out<<"time,x,y,vx,vy,ax,ay,jx,jy,curvature,reference_y\n";
    cur<<"u,curvature\n";
    out<<setprecision(12);cur<<setprecision(12);
    for(size_t i=0;i+1<c.u.size();i++)for(int j=0;j<=samplesPerSegment;j++){
        double u=c.u[i]+(c.u[i+1]-c.u[i])*j/samplesPerSegment;
        Vec p,v,a;c.eval(u,p,v,a);double k=curvature(v,a);
        double h=c.u[i+1]-c.u[i];
        Vec jrk=(c.p[i]*12.0+c.p[i+1]*(-12.0)+(c.m[i]+c.m[i+1])*(6.0*h))/(h*h*h);
        if(c.quintic){double z=(u-c.u[i])/h;const auto &a=c.qcoef[i];
            jrk=((a[5]*(60*z)+a[4]*24)*z+a[3]*6)/(h*h*h);
        }
        out<<u<<","<<p.x<<","<<p.y<<","<<v.x<<","<<v.y<<","<<a.x<<","<<a.y
           <<","<<jrk.x<<","<<jrk.y<<","<<k<<","<<referenceY(p.x)<<"\n";
        cur<<u<<","<<k<<"\n";
    }
}

void saveSVG(const Curve& c){
    double xmin=1e100,xmax=-1e100,ymin=1e100,ymax=-1e100;
    vector<Vec> pts;
    int N=(int(c.u.size())-1)*samplesPerSegment;
    for(int i=0;i<=N;i++){
        double u=c.u.front()+(c.u.back()-c.u.front())*i/N;
        Vec p,v,a;c.eval(u,p,v,a);pts.push_back(p);
        xmin=min(xmin,p.x);xmax=max(xmax,p.x);
        ymin=min(ymin,p.y);ymax=max(ymax,p.y);
    }
    double xr=max(0.1,xmax-xmin),yr=max(0.1,ymax-ymin);
    xmin-=.1*xr;xmax+=.1*xr;ymin-=.1*yr;ymax+=.1*yr;
    auto X=[&](double x){return 45+820*(x-xmin)/(xmax-xmin);};
    auto Y=[&](double y){return 535-490*(y-ymin)/(ymax-ymin);};
    ofstream s("curve.svg");
    s<<"<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 910 580\">\n"
      <<"<rect width=\"910\" height=\"580\" fill=\"white\"/>\n"
      <<"<text x=\"45\" y=\"23\" font-family=\"sans-serif\" font-size=\"16\">C2 cubic swing trajectory + linear stance</text>\n";
    if(openC2){
        s<<"<line x1=\""<<X(c.p.back().x)<<"\" y1=\""<<Y(c.p.back().y)
         <<"\" x2=\""<<X(c.p.front().x)<<"\" y2=\""<<Y(c.p.front().y)
         <<"\" stroke=\"#159447\" stroke-width=\"3\" stroke-dasharray=\"10 5\"/>\n";
        s<<"<text x=\""<<X((c.p.front().x+c.p.back().x)*0.5)
         <<"\" y=\""<<Y(c.p.front().y)+19
         <<"\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"13\" fill=\"#159447\">stance: -0.75 m/s, zero acceleration</text>\n";
    }
    s<<"<polyline fill=\"none\" stroke=\"#2065bf\" stroke-width=\"3\" points=\"";
    for(Vec p:pts)s<<X(p.x)<<","<<Y(p.y)<<" ";
    s<<"\"/>\n";
    for(size_t k=0;k<c.p.size();++k){
        if(openC2 && k!=0 && k!=2 && k!=3 && k!=5)continue;
        Vec p=c.p[k];
        s<<"<circle cx=\""<<X(p.x)<<"\" cy=\""<<Y(p.y)<<"\" r=\"5\" fill=\"white\" stroke=\"#dc2626\" stroke-width=\"2\"/>\n";
    }
    s<<"</svg>\n";
}

void report(const Curve& c){
    cout<<fixed<<setprecision(6);
    double maxC2=0,maxTangentViolation=0,maxCurvatureError=0;
    for(size_t i=1;i+1<c.u.size();i++){
        double hl=c.u[i]-c.u[i-1],hr=c.u[i+1]-c.u[i];
        Vec dl=(c.p[i-1]-c.p[i])*(6/(hl*hl))+c.m[i-1]*(2/hl)+c.m[i]*(4/hl);
        Vec dr=(c.p[i+1]-c.p[i])*(6/(hr*hr))-c.m[i]*(4/hr)-c.m[i+1]*(2/hr);
        if(c.quintic){
            const auto &l=c.qcoef[i-1],&r=c.qcoef[i];
            dl=(l[2]*2+l[3]*6+l[4]*12+l[5]*20)/(hl*hl);
            dr=r[2]*2/(hr*hr);
        }
        maxC2=max(maxC2,sqrt(norm2(dl-dr)));
    }
    cout<<"Maximum C2 second-derivative jump: "<<maxC2<<"\n";
    if(openC2){Vec p0,v0,a0,p1,v1,a1;c.eval(c.u.front(),p0,v0,a0);c.eval(c.u.back(),p1,v1,a1);
      cout<<"OPEN C2 exact endpoints:\n"<<" start v="<<v0.x<<","<<v0.y<<" a="<<a0.x<<","<<a0.y
          <<"\n end v="<<v1.x<<","<<v1.y<<" a="<<a1.x<<","<<a1.y<<"\n";
    }
    if(flatStanceSegment>=0){
        auto r=coordinateRangeOnSegment(c,flatStanceSegment,'y',c.u[flatStanceSegment],c.u[flatStanceSegment+1]);
        cout<<"FLAT_STANCE (exact cubic C2): segment "<<flatStanceSegment
            <<" y min="<<r.first<<" max="<<r.second<<" target="<<flatStanceHeight<<"\n";
    }
    if(periodicC2){
        Vec l,v0,a0,r,vT,aT;c.eval(c.u.front(),l,v0,a0);c.eval(c.u.back(),r,vT,aT);
        cout<<"PERIODIC C2 enabled (exact spline boundary conditions)\n"
            <<"  loop position mismatch: "<<sqrt(norm2(l-r))<<"\n"
            <<"  loop velocity mismatch: "<<sqrt(norm2(v0-vT))<<"\n"
            <<"  loop acceleration mismatch: "<<sqrt(norm2(a0-aT))<<"\n";
    }
    if(leg.enabled){
        EnergyStats e=evaluateEnergy(c, max(100,samplesPerSegment*3));
        double T=c.u.back()-c.u.front();
        cout<<"2R LEG DYNAMICS (fixed hip, planar, no impacts/contact switching)\n"
            <<"  optimized energy proxy ("<<leg.mode<<", motor efficiency="<<leg.efficiency<<"): "<<e.energy<<" J\n"
            <<"  average objective power: "<<e.energy/T<<" W\n"
            <<"  positive mechanical work: "<<e.positive<<" J; negative mechanical work: "<<e.negative<<" J\n"
            <<"  signed mechanical work: "<<e.signedWork<<" J; peak sampled single-motor |power|: "<<e.peakAbs<<" W\n"
            <<"  invalid/singular IK samples: "<<e.invalid<<"; model penalty: "<<e.penalty<<"\n";
        if(e.invalid)cout<<"  WARNING: trajectory contains unreachable/singular samples; energy result is NOT valid.\n";
    }
    if(jerkWeight>0)cout<<"Minimum-jerk cost weight: "<<scientific<<jerkWeight<<fixed<<"\n";
    for(auto &t:tangentTargets){Vec p,v,a;c.eval(t.u,p,v,a);
        double errX=t.weightX>0?abs(v.x-t.v.x):0;
        double errY=t.weightY>0?abs(v.y-t.v.y):0;
        maxTangentViolation=max({maxTangentViolation,errX,errY});
        cout<<"Tangent at u="<<t.u<<": actual ("<<v.x<<", "<<v.y<<")";
        if(t.weightX>0)cout<<" x_target="<<t.v.x<<" x_error="<<errX;
        else cout<<" x=FREE";
        if(t.weightY>0)cout<<" y_target="<<t.v.y<<" y_error="<<errY;
        else cout<<" y=FREE";
        cout<<"\n";
    }
    for(auto &t:curvatureTargets){Vec p,v,a;c.eval(t.u,p,v,a);
        double actual=curvature(v,a);
        double err=isfinite(actual)?abs(actual-t.kappa):numeric_limits<double>::infinity();
        maxCurvatureError=max(maxCurvatureError,err);
        cout<<"Curvature target at u="<<t.u<<": actual "<<actual<<", error="<<err<<"\n";
    }
    double maxDerivativeViolation=0,maxAboveViolation=0;
    for(size_t i=0;i+1<c.u.size();i++)for(int j=0;j<=samplesPerSegment;j++){
        double u=c.u[i]+(c.u[i+1]-c.u[i])*j/samplesPerSegment;
        Vec p,v,a;c.eval(u,p,v,a);
        for(auto &bound:derivativeBounds){if(u<bound.from-1e-10||u>bound.to+1e-10)continue;
            double value=bound.component=='x'?v.x:v.y;
            maxDerivativeViolation=max({maxDerivativeViolation,positivePart(bound.lower-value),positivePart(value-bound.upper)});
        }
        for(auto &bound:aboveConstraints){if(u<bound.from-1e-10||u>bound.to+1e-10)continue;
            maxAboveViolation=max(maxAboveViolation,positivePart(referenceY(p.x)+bound.margin-p.y));
        }
    }
    double maxPositionViolation=0;
    for(auto &b:positionBounds){Vec p,v,a;c.eval(b.u,p,v,a);
        double val=b.component=='x'?p.x:p.y;
        maxPositionViolation=max({maxPositionViolation,positivePart(b.lower-val),positivePart(val-b.upper)});
    }
    cout<<"Maximum sampled position bound violation: "<<maxPositionViolation<<"\n";
    double maxWaypointViolation=0;
    for(const auto& b:waypointBounds){
        const Vec& p=c.p.at(openC2?openIndex(b.index):b.index);
        double value=b.component=='x'?p.x:p.y;
        double violation=boundError(value,b.lower,b.upper);
        maxWaypointViolation=max(maxWaypointViolation,abs(violation));
        cout<<"WAYPOINT_BOUND point #"<<b.index<<" "<<b.component
            <<" at time="<<c.u.at(openC2?openIndex(b.index):b.index)<<" actual="<<value
            <<" bounds=["<<b.lower<<", "<<b.upper<<"] violation="<<violation
            <<" mode="<<(b.hard?"HARD":"SOFT")<<"\n";
    }
    cout<<"Maximum waypoint-bound violation: "<<maxWaypointViolation<<"\n";
    double maxHardWaypointViolation=0;
    for(const auto& b:waypointBounds)if(b.hard){
        double value=b.component=='x'?c.p.at(openC2?openIndex(b.index):b.index).x:c.p.at(openC2?openIndex(b.index):b.index).y;
        maxHardWaypointViolation=max(maxHardWaypointViolation,boundError(value,b.lower,b.upper));
    }
    cout<<"Maximum HARD waypoint-bound violation: "<<maxHardWaypointViolation<<"\n";
    double maxPositionIntervalViolation=0;
    for(const auto& b:positionIntervalBounds){
        auto actual=coordinateRangeOnInterval(c,b.component,b.from,b.to);
        double violation=rangeViolation(actual,b.lower,b.upper);
        maxPositionIntervalViolation=max(maxPositionIntervalViolation,violation);
        cout<<"POSITION_INTERVAL_BOUND "<<b.component<<" ["<<b.from<<", "<<b.to
            <<"] actual_range=["<<actual.first<<", "<<actual.second
            <<"] bounds=["<<b.lower<<", "<<b.upper<<"] max_violation="<<violation<<"\n";
    }
    cout<<"Maximum position interval bound violation (analytic): "<<maxPositionIntervalViolation<<"\n";
    double maxSegmentPositionViolation=0;
    for(const auto& b:segmentPositionBounds){
        auto actual=coordinateRangeOnSegment(c,b.index,b.component,c.u[b.index],c.u[b.index+1]);
        double violation=rangeViolation(actual,b.lower,b.upper);
        maxSegmentPositionViolation=max(maxSegmentPositionViolation,violation);
        cout<<"SEGMENT_POSITION_BOUND #"<<b.index<<" "<<b.component
            <<" actual_range=["<<actual.first<<", "<<actual.second
            <<"] bounds=["<<b.lower<<", "<<b.upper<<"] max_violation="<<violation<<"\n";
    }
    cout<<"Maximum segment position bound violation (analytic): "<<maxSegmentPositionViolation<<"\n";
    for(const auto& b:averageSpeedConstraints){
        double length=arcLength(c,b.from,b.to),dt=b.to-b.from,value=length/dt;
        cout<<"Average SPEED ["<<b.from<<", "<<b.to<<"] length="<<length
            <<" duration="<<dt<<" value="<<value<<" target/bounds=["<<b.lower<<", "<<b.upper
            <<"] violation="<<boundError(value,b.lower,b.upper)<<"\n";
    }
    for(const auto& b:averageVelocityConstraints){
        double value=meanVelocity(c,b.from,b.to,b.axis);
        cout<<"Average VELOCITY "<<b.axis<<" ["<<b.from<<", "<<b.to<<"] value="<<value
            <<" target/bounds=["<<b.lower<<", "<<b.upper<<"] violation="<<boundError(value,b.lower,b.upper)<<"\n";
    }
    for(const auto& b:timeBounds){
        double value=c.u.at(openC2?openIndex(b.index):b.index);
        cout<<"TIME_BOUND point #"<<b.index<<" actual="<<value
            <<" violation="<<boundError(value,b.lower,b.upper)<<"\n";
    }
    cout<<"User POINTs and optimized times (implicit knots excluded):\n";
    for(size_t i=0;i<points.size();++i){
        int j=openC2?openIndex(int(i)):int(i);
        cout<<"  POINT "<<c.u[j]<<" "<<c.p[j].x<<" "<<c.p[j].y
            <<"  [time="<<(freeTime[i]?"free":"fixed")<<", x="<<(freeX[i]?"free":"fixed")<<", y="<<(freeY[i]?"free":"fixed")<<"]\n";
    }
    // Analytic worst-case bounds: a cubic segment has a QUADRATIC velocity component.
    // Therefore any component velocity extrema occur at endpoints or at one interior critical point.
    double maxSegmentBoundViolation=0, maxSegmentTargetError=0;
    for(const auto& b:segmentDerivativeBounds){
        int i=b.index;double h=c.u[i+1]-c.u[i];
        Vec p,v0,a0,v1,a1; c.eval(c.u[i],p,v0,a0);c.eval(c.u[i+1],p,v1,a1);
        auto component=[&](Vec v){return b.component=='x'?v.x:v.y;};
        double lo=min(component(v0),component(v1)),hi=max(component(v0),component(v1));
        if(c.quintic){
            for(int j=1;j<256;j++){
                Vec vp,ap;c.eval(c.u[i]+h*j/256.0,p,vp,ap);
                lo=min(lo,component(vp));hi=max(hi,component(vp));
            }
        }else{
            double k=(component(a1)-component(a0))/h;
            if(abs(k)>1e-14){double dt=-component(a0)/k;
                if(dt>0&&dt<h){Vec vp,ap;c.eval(c.u[i]+dt,p,vp,ap);lo=min(lo,component(vp));hi=max(hi,component(vp));}
            }
        }
        double violation=max(positivePart(b.lower-lo),positivePart(hi-b.upper));
        maxSegmentBoundViolation=max(maxSegmentBoundViolation,violation);
        cout<<"SEGMENT_DERIVATIVE_BOUND #"<<i<<" "<<b.component
            <<" actual_range=["<<lo<<", "<<hi<<"] bounds=["<<b.lower<<", "<<b.upper
            <<"] max_violation="<<violation<<"\n";
    }
    for(const auto& b:segmentDerivativeTargets){
        int i=b.index;double h=c.u[i+1]-c.u[i];
        Vec p,v0,a0,v1,a1;c.eval(c.u[i],p,v0,a0);c.eval(c.u[i+1],p,v1,a1);
        auto component=[&](Vec v){return b.component=='x'?v.x:v.y;};
        double lo=min(component(v0),component(v1)),hi=max(component(v0),component(v1));
        if(c.quintic){
            for(int j=1;j<256;j++){
                Vec vp,ap;c.eval(c.u[i]+h*j/256.0,p,vp,ap);
                lo=min(lo,component(vp));hi=max(hi,component(vp));
            }
        }else{
            double k=(component(a1)-component(a0))/h;
            if(abs(k)>1e-14){double dt=-component(a0)/k;
                if(dt>0&&dt<h){Vec vp,ap;c.eval(c.u[i]+dt,p,vp,ap);lo=min(lo,component(vp));hi=max(hi,component(vp));}
            }
        }
        double maxErr=max(abs(lo-b.target),abs(hi-b.target));
        maxSegmentTargetError=max(maxSegmentTargetError,maxErr);
        cout<<"SEGMENT_DERIVATIVE_TARGET #"<<i<<" "<<b.component
            <<" actual_range=["<<lo<<", "<<hi<<"] target="<<b.target
            <<" max_abs_error="<<maxErr<<"\n";
    }
    cout<<"Maximum segment derivative bound violation: "<<maxSegmentBoundViolation<<"\n";
    cout<<"Maximum segment derivative target deviation: "<<maxSegmentTargetError<<"\n";
    cout<<"Maximum sampled derivative inequality violation: "<<maxDerivativeViolation<<"\n"
        <<"Maximum sampled above-reference violation: "<<maxAboveViolation<<"\n"
        <<"NOTE: interval/segment inequalities remain soft except HARD waypoint bounds.\n";
}
int main(int argc,char** argv){
    try {
        loadConfig(argc>1?argv[1]:"constraints.txt");
        if(points.size()<2||points.size()!=knots.size())throw runtime_error("Need >=2 points; c.u and points must match");
        for(size_t i=1;i<knots.size();i++)if(knots[i]<=knots[i-1])throw runtime_error("Knots must strictly increase");
        for(auto &t:tangentTargets)if(t.u<knots.front()||t.u>knots.back())throw runtime_error("Tangent target outside range");
        for(auto &t:curvatureTargets)if(t.u<knots.front()||t.u>knots.back())throw runtime_error("Curvature target outside range");
        vector<double> z=initialParameters();
        projectHardWaypointBounds(z);
        // The exact FLAT_STANCE constraints are linear in free Y coordinates
        // for GIVEN waypoint times, but the feasible height box can disappear
        // for a particular timing. Search the timing simplex FIRST, rather
        // than refusing to optimize after the equally spaced starting guess.
        // No changes to the constraints.txt command format are necessary.
        if(flatStanceSegment>=0){
            struct Seed { double cost; vector<double> z; };
            vector<Seed> seeds;
            auto testSeed=[&](const vector<double>& q){
                try {
                    Curve curve=curveFromParameters(q);
                    (void)curve;
                    double cost=objective(q);
                    if(isfinite(cost))seeds.push_back({cost,q});
                }catch(const runtime_error&){}
            };
            testSeed(z);
            int timeOffset=int(z.size());
            for(const auto& g:timeGroups)if(g.last-g.first>1)timeOffset-=g.last-g.first;
            if(timeOffset<int(0))throw runtime_error("Internal error computing time variable offset");
            int numTimeVars=int(z.size())-timeOffset;
            if(numTimeVars>0){
                mt19937_64 rng(0xC2F1A7ULL); // repeatable runs
                uniform_real_distribution<double> unif(1e-9,1.0);
                // Multiple concentration regimes explore both balanced times
                // and strongly nonuniform (yet MIN_SEGMENT_TIME-safe) times.
                const int searches=360;
                for(int iteration=0;iteration<searches;++iteration){
                    auto trial=z;
                    int off=timeOffset;
                    for(const auto& g:timeGroups){
                        int n=g.last-g.first;
                        if(n<=1)continue;
                        double alpha=(iteration%3==0?0.45:(iteration%3==1?1.0:2.5));
                        for(int j=0;j<n;++j){
                            // Gamma-distributed positive segment shares;
                            // log weights are converted to valid durations by
                            // the existing exact time-anchor softmax.
                            gamma_distribution<double> gamma(alpha,1.0);
                            trial[off+j]=log(max(1e-12,gamma(rng)));
                        }
                        off+=n;
                    }
                    testSeed(trial);
                }
            }
            if(seeds.empty())throw runtime_error(
                "No feasible FLAT_STANCE configuration found with HARD Y bounds. "
                "Try adding a swing waypoint or widening height/timing ranges; "
                "the existing cubic spline may be over-constrained.");
            sort(seeds.begin(),seeds.end(),[](const Seed& a,const Seed& b){return a.cost<b.cost;});
            cerr<<"FLAT_STANCE feasible initial timing candidates: "<<seeds.size()<<"\n";
            // Optimize from several distinct feasible timing distributions.
            // Unlike a single invalid initial guess, all these starts preserve
            // exact flatness and hard bound satisfaction from the outset.
            vector<double> bestZ;
            double bestCost=numeric_limits<double>::infinity();
            int restarts=min(3,int(seeds.size()));
            for(int r=0;r<restarts;++r){
                // Spread restarts through the best ~20 seeds rather than using
                // three almost identical starts.
                int chosen=(r==0?0:(r==1?min(5,int(seeds.size())-1):min(15,int(seeds.size())-1)));
                auto candidate=optimize(seeds[chosen].z);
                double value=objective(candidate);
                cerr<<"FLAT_STANCE restart "<<(r+1)<<" objective "<<value<<"\n";
                if(value<bestCost){bestCost=value;bestZ=move(candidate);}
            }
            z=move(bestZ);
        }else z=optimize(z);
        Curve c=curveFromParameters(z);
        report(c);saveCSV(c);savePolynomialCSV(c);saveMotorCSV(c);saveSVG(c);
        cout<<"Files written: curve.csv, polynomials_global_time.csv, curvature.csv, curve.svg"<<(leg.enabled?", motor_dynamics.csv":"")<<"\n";
    }catch(const exception &e){cerr<<"Error: "<<e.what()<<"\n";return 1;}
}
