import csv
from io import StringIO

from django.contrib.sessions.models import Session
from django.shortcuts import render
from django.views.decorators.http import require_GET
from rest_framework import mixins, viewsets
from rest_framework.decorators import action
from rest_framework.request import Request
from rest_framework.response import Response

from .models import HLAAlleleList, Run
from .serializers import RunSerializer
from .utils import HLAInterpretationRow


class RunViewSet(
    mixins.ListModelMixin,
    viewsets.GenericViewSet,
):
    serializer_class = RunSerializer
    queryset = Run.objects.prefetch_related(
        "interpretations",
        "interpretations__matching_allele_pairs",
        "unmatched_exon2s",
        "unmatched_exon3s",
        "bad_length_samples",
        "samples_with_invalid_bases",
    )

    # We override get_queryset so that only the runs (and there should be only
    # one) associated with the request's session is included.  This also
    # prevents Runs from being shown to connections with other sessions,
    # eliminating the need for a custom permission.
    def get_queryset(self):
        session: Session = Session.objects.get(pk=self.request.session.session_key)
        return self.queryset.filter(session=session)

    @action(methods=["get"], detail=True)
    def get_csv(self, request: Request, pk: int = None):
        run: Run = self.get_object()
        if not run.is_complete():
            return Response({"completed": False, "output_csv": None})

        csv_rows: list[HLAInterpretationRow] = []
        for interp in run.interpretations.order_by("index"):
            csv_rows.append(
                HLAInterpretationRow.summary_row(interp.as_hla_interpretation)
            )

        output_content = StringIO()
        output_csv = csv.DictWriter(
            output_content,
            (
                "enum",
                "alleles_clean",
                "alleles",
                "ambiguous",
                "homozygous",
                "mismatch_count",
                "mismatches",
                "exon2",
                "intron",
                "exon3",
            ),
        )
        output_csv.writeheader()
        output_csv.writerows(x.model_dump() for x in csv_rows)

        return Response({"completed": True, "output_csv": output_content.getvalue()})


@require_GET
def index(request: Request):
    hla_allele_lists = HLAAlleleList.objects.all()
    if not request.session.session_key:
        request.session.create()

    return render(
        request,
        "hla_typing/index.html",
        {
            "session_key": request.session.session_key,
            "allele_lists": hla_allele_lists,
        },
    )
