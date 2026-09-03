import csv
from io import StringIO

from django.contrib.sessions.models import Session
from django.shortcuts import render
from django.views.decorators.http import require_GET
from rest_framework import mixins, permissions, viewsets
from rest_framework.decorators import action
from rest_framework.request import Request
from rest_framework.response import Response
from rest_framework.views import APIView

from .models import HLAAlleleList, Run
from .serializers import RunSerializer
from .utils import HLAInterpretationRow


# The "session_key" field of request.session should be set in the
# initial view that creates the page.  This will then get carried around
# with all subsequent requests (e.g. API calls).
class SessionPermission(permissions.BasePermission):
    """
    Determines whether the requesting session can access a view.
    """

    def has_object_permission(
        self,
        request: Request,
        view: APIView,
        obj: Run,
    ):
        requesting_session: Session = Session.objects.get(
            pk=request.session.session_key
        )
        if obj.session == requesting_session:
            return True
        return False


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
    permission_classes = [SessionPermission]

    # We override get_queryset so that only the runs (and there should be only
    # one) associated with the request's session is included.
    def get_queryset(self):
        session: Session = Session.objects.get(pk=self.request.session.session_key)
        return self.queryset.filter(session=session)

    @action(methods=["get"], detail=True)
    def get_csv(self, request, pk=None):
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
def index(request):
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
