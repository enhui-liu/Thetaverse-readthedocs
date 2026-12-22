"""Keep declared units honest across the existing transformation API."""

import copy
import functools
import inspect

from ..core.exceptions import ValidationError


def track_measurement(function):
    """Track typed transformations; legacy undeclared objects remain compatible."""

    @functools.wraps(function)
    def wrapped(tdata, *args, **kwargs):
        contract = copy.deepcopy(tdata.uns.get("thetaspec_measurement"))
        if contract is None:
            return function(tdata, *args, **kwargs)
        params = inspect.signature(function).bind(tdata, *args, **kwargs)
        params.apply_defaults()
        layer = params.arguments.get("layer")
        if layer is not None:
            contract = copy.deepcopy(tdata.uns.get("layer_measurements", {}).get(layer))
            if contract is None:
                raise ValidationError("input layer has no declared measurement semantics")
        name = function.__name__
        had_raw = "counts" in tdata.layers
        if name == "rarefy" and contract["measurement_type"] not in {
            "count",
            "counts",
            "read_count",
            "gene_count",
        }:
            raise ValidationError("typed rarefaction requires declared integer count measurements")
        result = function(tdata, *args, **kwargs)
        output = copy.deepcopy(contract)
        if name == "relative_abundance":
            output.update(
                measurement_type="relative_abundance",
                unit="percent" if params.arguments["percent"] else "fraction",
            )
        elif name == "presence_absence":
            output.update(measurement_type="presence_absence", unit="presence_absence")
        elif name == "normalize_total":
            output.update(measurement_type="total_scaled_abundance", unit="scaled_to_target_total")
        elif name == "clr":
            output.update(measurement_type="log_ratio", unit="dimensionless")
        elif name == "log_transform":
            output.update(measurement_type="log_transformed", unit="dimensionless")
        elif name == "scale_features":
            if params.arguments.get("unit_variance", True):
                output.update(measurement_type="standardized", unit="dimensionless")
            else:
                output["measurement_type"] = (
                    "centered"
                    if params.arguments.get("center", True)
                    else contract["measurement_type"]
                )
        elif name == "rarefy":
            output["measurement_type"] = contract["measurement_type"]
        result.uns["thetaspec_measurement"] = copy.deepcopy(output)
        layers = copy.deepcopy(result.uns.get("layer_measurements", {}))
        # Existing untyped layers cannot be relabelled retrospectively.
        if "counts" in result.layers and "counts" not in layers and not had_raw:
            layers["counts"] = contract
        if params.arguments.get("out_layer"):
            layers[params.arguments["out_layer"]] = copy.deepcopy(output)
        result.uns["layer_measurements"] = layers
        history = copy.deepcopy(result.uns.get("measurement_history", []))
        history.append(
            {
                "operation": "pp." + name,
                "input": copy.deepcopy(contract),
                "output": copy.deepcopy(output),
                "input_layer": layer,
                "output_layer": params.arguments.get("out_layer"),
            }
        )
        result.uns["measurement_history"] = history
        result.record(
            "core.measurement_conversion",
            operation_name=name,
            input=contract,
            output=output,
            input_layer=layer,
        )
        return result

    return wrapped
