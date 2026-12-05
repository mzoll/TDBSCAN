
# Instructional



## writing your own connector

To write your own _Connector_, simply inherit from the `ConnectorSingle` class and implement the `eval()` function

    class MyConnector final : public ConnectorSingle<MyBlib> {
      bool eval(const MyBlib& b1, const MyBlib& b2) { return ...;};
    }


